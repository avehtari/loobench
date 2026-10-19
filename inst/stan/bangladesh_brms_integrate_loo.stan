// Bernoulli-logit varying-slope model (bangladesh:
//   use.contraception ~ urban + (urban | district)),
// Integrated-LOGO log_lik in generated quantities, one variant:
//   log_lik_g[N_1]: 2-D embedded Laplace (laplace_marginal_tol)
// over the 2-D per-district group-specific parameters
// (registry integration = "la").  The 2-D nested Gauss-Kronrod
// integrands are defined below, but the quadrature output is not emitted
// (see the generated quantities block).
//   theta_g = (r_int, r_urban) ~ N(0, Σ),  Σ = diag(sd_1) L_1 L_1' diag(sd_1).
//
// Quadrature: variadic integrate_1d_gauss_kronrod_tol (CmdStan 2.40),
//   nested 2-D, with a bernoulli_logit likelihood (no nu, no sigma).
// Laplace:    as in verbagg_brms_integrate_loo.stan (laplace_marginal_tol).
// Z_1_1 (intercept) ≡ 1, so theta_g1 enters the eta of every obs directly;
// Z_1_2 = urban.

functions {
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    return transpose(diag_pre_multiply(SD, L) * z);
  }

  // ── nested-quadrature integrands (reparam theta_g = chol(Σ) z) ──
  // Packing (theta): [1]=sd1_1, [2]=sd1_2, [3]=rho,
  //   [4..3+K]=mu_fix, [4+K..3+2K]=Z2(urban);
  //   inner appends z1 at [4+2K].
  // x_i: [1]=K, [2..1+K]=Y (0/1).
  real inner_integrand(real z2, real notused, array[] real theta,
                       data array[] real x_r, data array[] int x_i) {
    int  K     = x_i[1];
    real sd1_1 = theta[1];
    real sd1_2 = theta[2];
    real rho   = theta[3];
    real z1    = theta[4 + 2 * K];
    real sqrt1m = sqrt(fmax(1 - rho * rho, 0.0));
    real tg1 = sd1_1 * z1;
    real tg2 = sd1_2 * (rho * z1 + sqrt1m * z2);
    real lp = -0.5 * z2 * z2 - 0.5 * log(2 * pi());
    for (k in 1:K) {
      real eta = theta[3 + k] + tg1 + tg2 * theta[3 + K + k];
      lp += bernoulli_logit_lpmf(x_i[1 + k] | eta);
    }
    real p = exp(lp);
    return (is_inf(p) || is_nan(p)) ? 0 : p;
  }
  real outer_integrand(real z1, real notused, array[] real theta,
                       data array[] real x_r, data array[] int x_i,
                       data real inner_reltol, data int inner_max_depth) {
    array[num_elements(theta) + 1] real theta_inner;
    for (i in 1:num_elements(theta)) theta_inner[i] = theta[i];
    theta_inner[num_elements(theta) + 1] = z1;
    // abs_tol = 1e-4 (not 1e-8): the inner integral is tiny when the
    // outer probes z1 in the deep tail of phi(z1); a strict abs floor
    // makes the K21 relative-error test throw on accumulated round-off.
    real inner = integrate_1d_gauss_kronrod_tol(inner_integrand,
                   -8.0, 8.0, inner_reltol, 1e-4, inner_max_depth,
                   theta_inner, x_r, x_i);
    real result = inner * exp(-0.5 * z1 * z1) / sqrt(2 * pi());
    return (is_inf(result) || is_nan(result)) ? 0 : result;
  }

  // ── Laplace per-group log-likelihood (theta = (r_int, r_urban)) ──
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
  vector<lower=0>[N] weights;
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
  real<lower=0> integrate_1d_reltol;        // outer quadrature reltol
  real<lower=0> inner_integrate_1d_reltol;  // inner quadrature reltol
  int<lower=0>  integrate_1d_max_depth;     // shared bisection depth
  real<lower=0> tolerance;                  // Laplace tolerance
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
}
parameters {
  vector[Kc] b;
  real Intercept;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
}
transformed parameters {
  matrix[N_1, M_1] r_1 = scale_r_cor(z_1, sd_1, L_1);
  vector[N_1] r_1_1 = r_1[, 1];
  vector[N_1] r_1_2 = r_1[, 2];
  real lprior = 0;
  lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 2 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
    }
    for (n in 1:N) {
      target += weights[n] * bernoulli_logit_lpmf(Y[n] | mu[n]);
    }
  }
  target += lprior;
  target += std_normal_lpdf(to_vector(z_1));
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  corr_matrix[M_1] Cor_1 = multiply_lower_tri_self_transpose(L_1);
  vector<lower=-1,upper=1>[NC_1] cor_1;
  for (k in 1:M_1) {
    for (j in 1:(k - 1)) {
      cor_1[choose(k - 1, 2) + j] = Cor_1[j, k];
    }
  }
  // Laplace only: the bernoulli 2-D nested adaptive Gauss-Kronrod quad
  // is numerically too fragile here (the K21 relative-error test throws
  // on deep-tail draws and stops the whole fit; ~18 min/rep when it
  // completes).  Laplace is the only integration variant that runs
  // here.  It is not a reference: the Laplace approximation can have a
  // large bias on non-Gaussian groups with several parameters
  // (on verbagg, psis_int_la differs from cvbridge_mm by -21.9 nat).
  // psis_int_la is therefore a method under test.  The audit scores it
  // against the per-cell reference; it is never an exact value.
  // psis_int_qu (2-D quad cross-check) is not implemented for this cell.
  // Emits `log_lik_g` (single variant; registry integration = "la"
  // supplies the display tag).
  vector[N_1] log_lik_g;
  {
    vector[N] mu_fix = Intercept + Xc * b;
    for (g in 1:N_1) {
      int Kg = subj_size[g];

      // ── 2-D Laplace ──
      array[Kg] int Yg;
      vector[Kg] Z2g;
      vector[Kg] mfg;
      for (k in 1:Kg) {
        int n = subj_obs[g, k];
        Yg[k]  = Y[n];
        Z2g[k] = Z_1_2[n];
        mfg[k] = mu_fix[n];
      }
      vector[2] theta_init = [r_1_1[g], r_1_2[g]]';
      log_lik_g[g] = laplace_marginal_tol(
        bern_group_ll, (Kg, Yg, Z2g, mfg),
        2,
        cov_group, (sd_1, L_1),
        (theta_init, tolerance, max_num_steps, solver,
         max_steps_line_search, 1));
    }
  }
}
