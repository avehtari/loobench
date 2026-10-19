// Beta-binomial varying-intercept model (nabiximols): integrated
// LOO log_lik in generated quantities. Each per-obs term is conditional
// on the other observations of the same subject.
//
// Base: nabiximols_brms_w.stan (brms 2.23.1 output for
//   cu | trials(set) ~ group * week + cu_baseline + (1 | id)
// ). Parameters, model block and priors are identical (normalized
// `target += _lpdf` form, which bridge sampling needs).
//
// Semantics (per-observation LOO):
//
//   For obs n with subject j = J_1[n] of size n_j, the program reports
//     log_lik[n] = log p(y_n | y_{j\n}, θ)
//                = log L_full_j(θ) - log L_loo_{j,n}(θ)
//   where
//     L_full_j(θ)    = ∫ N(r | 0, sd_1[1]) ∏_{k ∈ j}      BB_k(r) dr
//     L_loo_{j,n}(θ) = ∫ N(r | 0, sd_1[1]) ∏_{k ∈ j, k≠n} BB_k(r) dr
//     BB_k(r)        = BetaBinom(Y[k] | trials[k], μ_k(r)·phi, (1-μ_k(r))·phi)
//     μ_k(r)         = inv_logit(Intercept + Xc[k,]·b + Z_1_1[k]·r)
//
//   This is the correct per-obs LOO target for any subject-level 1-D
//   group-level parameter:
//   - The integral removes r_j, so LOO does not destabilize any
//     parameter. The expected PSIS Pareto-k is low in all folds,
//     for singletons and for multi-obs subjects.
//   - For singletons (n_j = 1) the denominator integral equals
//     ∫ N(r | 0, sd_1[1]) dr = 1, so log_lik[n] = log L_full_j(θ),
//     the per-subject marginal. The program skips the denominator
//     integral in that case.
//
// Cost per posterior draw: N_1 (= 105) per-subject full integrals and
// N (= 257) per-obs LOO integrals. The marginal variant computes N.
// The cost is about 1.5× the marginal cost. Each integrand has
// ≤ max_nj BB factors; nabiximols has max_nj = 3.
//
// LOGO (leave-one-group-out, joint log score over a subject's obs)
// uses a different aggregation: one log_lik per subject j, equal to
// log L_full_j(θ). This program emits it as `log_lik_g`.

functions {
  // ∫ N(r | 0, sigma_r) * ∏_{k=1..K} BB(y_k | T_k, μ_k(r)·phi, (1-μ_k(r))·phi) dr
  //
  // Packing convention (all dynamic; K is read from y_i[1]):
  //   theta[1]         = sigma_r        (sd_1[1])
  //   theta[2]         = phi
  //   theta[3..2+K]    = mu_fix per obs (Intercept + Xc[k,]·b)
  //   theta[3+K..2+2K] = Z per obs      (Z_1_1[k])
  //   y_i[1]           = K
  //   y_i[2..1+K]      = Y per obs
  //   y_i[2+K..1+2K]   = trials per obs
  real integrand_subj(real r, real notused, array[] real theta,
                      array[] real x_r, array[] int y_i) {
    real sigma_r = theta[1];
    real phi     = theta[2];
    int  K       = y_i[1];
    real lp = normal_lpdf(r | 0, sigma_r);
    for (k in 1:K) {
      real mu_fix = theta[2 + k];
      real Zk     = theta[2 + K + k];
      int  yk     = y_i[1 + k];
      int  tk     = y_i[1 + K + k];
      // Clip μ strictly inside (0, 1). beta_binomial_lpmf rejects a
      // zero parameter as a hard error; inv_logit saturates at
      // |eta| > ~36 in double precision.
      real mu_raw = inv_logit(mu_fix + Zk * r);
      real mu     = fmax(fmin(mu_raw, 1 - 1e-12), 1e-12);
      lp += beta_binomial_lpmf(yk | tk, mu * phi, (1 - mu) * phi);
    }
    real p = exp(lp);
    return (is_inf(p) || is_nan(p)) ? 0 : p;
  }
}
data {
  int<lower=1> N;  // total number of observations
  array[N] int Y;  // response variable
  array[N] int trials;  // number of trials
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
  int prior_only;  // should the likelihood be ignored?
  real<lower=0> integrate_1d_reltol;  // 1-D quadrature relative tolerance
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X without an intercept
  vector[Kc] means_X;  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }

  // Subject -> obs map. Padded to max_nj for fixed declaration; the
  // integrand only reads the first subj_size[j] entries via the K
  // count packed in y_i[1].
  array[N_1] int subj_size = rep_array(0, N_1);
  for (n in 1:N) subj_size[J_1[n]] += 1;
  int max_nj = max(subj_size);
  array[N_1, max_nj] int subj_obs = rep_array(0, N_1, max_nj);
  {
    array[N_1] int subj_ptr = rep_array(0, N_1);
    for (n in 1:N) {
      int j = J_1[n];
      subj_ptr[j] += 1;
      subj_obs[j, subj_ptr[j]] = n;
    }
  }
}
parameters {
  vector[Kc] b;  // regression coefficients
  real Intercept;  // temporary intercept for centered predictors
  real<lower=0> phi;  // precision parameter
  vector<lower=0>[M_1] sd_1;  // group-level standard deviations
  array[M_1] vector[N_1] z_1;  // standardized group-level effects
}
transformed parameters {
  vector[N_1] r_1_1;  // actual group-level effects
  // prior contributions to the log posterior
  real lprior = 0;
  r_1_1 = (sd_1[1] * (z_1[1]));
  lprior += normal_lpdf(b | 0, 3);
  lprior += normal_lpdf(Intercept | 0, 3);
  lprior += gamma_lpdf(phi | 0.01, 0.01);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
}
model {
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    mu = inv_logit(mu);
    for (n in 1:N) {
      target += weights[n] * (beta_binomial_lpmf(Y[n] | trials[n], mu[n] .* phi, (1 - mu[n]) .* phi));
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept - dot_product(means_X, b);

  // Integrated per-observation LOO log_lik:
  //   log_lik[n] = log L_full_{J_1[n]} - log L_loo_{J_1[n], n}.
  vector[N] log_lik;
  // Per-subject integrated LOGO log_lik (= log L_full_j). It needs no
  // extra computation, because log_L_full[j] is the LOO numerator.
  // Use it for PSIS-LOGO with target log p(y_j | y_{-j}, θ_pop), the
  // joint log score of the held-out subject's obs.
  vector[N_1] log_lik_g;
  {
    // Population part of the linear predictor (no group-level parameter).
    vector[N] mu_fix = rep_vector(0.0, N);
    mu_fix += Intercept + Xc * b;

    // Step 1: log L_full_j per subject (one 1-D integral each).
    array[N_1] real log_L_full;
    for (j in 1:N_1) {
      int Kj = subj_size[j];
      array[2 + 2 * Kj] real theta_full;
      array[1 + 2 * Kj] int xi_full;
      theta_full[1] = sd_1[1];
      theta_full[2] = phi;
      xi_full[1] = Kj;
      for (k in 1:Kj) {
        int n = subj_obs[j, k];
        theta_full[2 + k]      = mu_fix[n];
        theta_full[2 + Kj + k] = Z_1_1[n];
        xi_full[1 + k]         = Y[n];
        xi_full[1 + Kj + k]    = trials[n];
      }
      log_L_full[j] = log(integrate_1d(integrand_subj,
                                       negative_infinity(),
                                       positive_infinity(),
                                       theta_full, {0.0}, xi_full,
                                       integrate_1d_reltol));
      log_lik_g[j] = log_L_full[j];  // expose as LOGO log_lik
    }

    // Step 2: log_lik[n] = log L_full_j - log L_loo_{j,n}.
    // For singletons (Kj = 1) the denominator integral is 1 by
    // construction (no BB factors, so ∫ N(r|0,σ) dr = 1). Then
    // log L_loo = 0 and log_lik[n] = log L_full_j.
    for (n in 1:N) {
      int j  = J_1[n];
      int Kj = subj_size[j];
      if (Kj == 1) {
        log_lik[n] = log_L_full[j];
      } else {
        int Kloo = Kj - 1;
        array[2 + 2 * Kloo] real theta_loo;
        array[1 + 2 * Kloo] int xi_loo;
        theta_loo[1] = sd_1[1];
        theta_loo[2] = phi;
        xi_loo[1] = Kloo;
        int kk = 0;
        for (k in 1:Kj) {
          int m = subj_obs[j, k];
          if (m != n) {
            kk += 1;
            theta_loo[2 + kk]        = mu_fix[m];
            theta_loo[2 + Kloo + kk] = Z_1_1[m];
            xi_loo[1 + kk]           = Y[m];
            xi_loo[1 + Kloo + kk]    = trials[m];
          }
        }
        real log_L_loo = log(integrate_1d(integrand_subj,
                                          negative_infinity(),
                                          positive_infinity(),
                                          theta_loo, {0.0}, xi_loo,
                                          integrate_1d_reltol));
        log_lik[n] = log_L_full[j] - log_L_loo;
      }
    }
  }
}
