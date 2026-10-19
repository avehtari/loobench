// Beta-binomial varying-intercept model (gcse_bb:
//   course_rounded | trials(100) ~ 1 + female + (1 | school)),
// Two integrated-LOGO log_lik vectors in generated quantities:
//   log_lik_g_qu[N_1]: 1-D adaptive quadrature (integrate_1d)
//   log_lik_g_la[N_1]: embedded Laplace (laplace_marginal_tol)
// over the 1-D per-group (school) intercept r ~ N(0, sd_1[1]).
//
// Quadrature base: nabiximols_brms_integrate_loo.stan.
// Laplace base:    verbagg_brms_integrate_loo.stan.
// Only the per-subject full marginal (= LOGO log_lik_g) is computed;
// per-obs LOO log_lik is not needed (R computes the conditional
// log_lik for `psis` on LOGO from the posterior draws).

functions {
  // ∫ N(r|0,sigma_r) ∏_k BB(y_k | T_k, μ_k(r)·phi, (1-μ_k)·phi) dr
  // Packing: theta[1]=sigma_r, theta[2]=phi, theta[3..2+K]=mu_fix,
  //          theta[3+K..2+2K]=Z; y_i[1]=K, y_i[2..1+K]=Y,
  //          y_i[2+K..1+2K]=trials.
  real integrand_subj(real r, real notused, array[] real theta,
                      array[] real x_r, array[] int y_i) {
    real sigma_r = theta[1];
    real phi     = theta[2];
    int  K       = y_i[1];
    real lp = normal_lpdf(r | 0, sigma_r);
    for (k in 1:K) {
      real mu_raw = inv_logit(theta[2 + k] + theta[2 + K + k] * r);
      real mu     = fmax(fmin(mu_raw, 1 - 1e-12), 1e-12);
      lp += beta_binomial_lpmf(y_i[1 + k] | y_i[1 + K + k],
                               mu * phi, (1 - mu) * phi);
    }
    real p = exp(lp);
    return (is_inf(p) || is_nan(p)) ? 0 : p;
  }

  // Laplace per-group log-likelihood (theta = 1-D school intercept r).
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
  // 1×1 prior covariance of the per-group intercept.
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
  vector<lower=0>[N] weights;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1;
  int prior_only;
  real<lower=0> integrate_1d_reltol;   // 1-D quadrature relative tolerance
  real<lower=0> tolerance;             // Laplace convergence tolerance
  // Laplace linear algebra, not the optimizer: 1 = Cholesky of W,
  // 2 = Cholesky of K, 3 = LU of I+KW.  Use 1: on these models solver 2
  // returns NaN without an error and solver 3 stops the chain.
  int<lower=1,upper=3> solver;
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
  int max_num_steps = 100;
  int max_steps_line_search = 100;
}
parameters {
  vector[Kc] b;
  real Intercept;
  real<lower=0> phi;
  vector<lower=0>[M_1] sd_1;
  array[M_1] vector[N_1] z_1;
}
transformed parameters {
  vector[N_1] r_1_1 = (sd_1[1] * (z_1[1]));
  real lprior = 0;
  lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
  lprior += gamma_lpdf(phi | 0.01, 0.01);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    mu = inv_logit(mu);
    for (n in 1:N) {
      target += weights[n] * beta_binomial_lpmf(Y[n] | trials[n],
                                mu[n] * phi, (1 - mu[n]) * phi);
    }
  }
  target += lprior;
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  vector[N_1] log_lik_g_qu;
  vector[N_1] log_lik_g_la;
  {
    vector[N] mu_fix = Intercept + Xc * b;
    for (g in 1:N_1) {
      int Kg = subj_size[g];

      // ── quadrature ──
      array[2 + 2 * Kg] real theta_full;
      array[1 + 2 * Kg] int xi_full;
      theta_full[1] = sd_1[1];
      theta_full[2] = phi;
      xi_full[1] = Kg;
      for (k in 1:Kg) {
        int n = subj_obs[g, k];
        theta_full[2 + k]      = mu_fix[n];
        theta_full[2 + Kg + k] = Z_1_1[n];
        xi_full[1 + k]         = Y[n];
        xi_full[1 + Kg + k]    = trials[n];
      }
      log_lik_g_qu[g] = log(integrate_1d(integrand_subj,
                                         negative_infinity(),
                                         positive_infinity(),
                                         theta_full, {0.0}, xi_full,
                                         integrate_1d_reltol));

      // ── Laplace ──
      array[Kg] int Yg;
      array[Kg] int Tg;
      vector[Kg] Zg;
      vector[Kg] mfg;
      for (k in 1:Kg) {
        int n = subj_obs[g, k];
        Yg[k]  = Y[n];
        Tg[k]  = trials[n];
        Zg[k]  = Z_1_1[n];
        mfg[k] = mu_fix[n];
      }
      vector[1] theta_init = [r_1_1[g]]';
      log_lik_g_la[g] = laplace_marginal_tol(
        bb_group_ll, (Kg, Yg, Tg, Zg, mfg, phi),
        1,
        cov_group_1d, (sd_1, ),
        (theta_init, tolerance, max_num_steps, solver,
         max_steps_line_search, 1));
    }
  }
}
