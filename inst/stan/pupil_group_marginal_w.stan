// Gaussian LMM (pupil): marginal-only model with per-subject weights.
// The likelihood is the integrated per-subject marginal log_lik_g (the
// Woodbury form integrates out the 2-D RE); subj_w[g] = 0 leaves out g.
// Tests the integrated `brute_marg` (fold refit + MC of log_lik_g) and
// the integrated `cvbridge_marg` (bridge_sampler on full vs leave-g-out
// marginal posteriors).  The target is normalized, so bridge sampling
// is valid.  Compile with compile_model_methods = TRUE.

functions {
  // V_g = sigma^2 I + Z_g Sigma Z_g', Sigma = Lm Lm' with
  // Lm = diag_pre_multiply(sd_1, L_1).  Capacitance form (Woodbury +
  // matrix-determinant lemma) in terms of Lm only.  B >= I by
  // construction, so no symmetry patch and no SPD inverse are needed.
  //
  // Warning: do not use the form that takes (Sigma_inv, log_det_Sigma).
  // It is algebraically identical but numerically unstable.
  // On the `cholesky_factor_corr` boundary it returns wrong finite
  // values that grow with |atanh(rho)|, then +Inf.  +Inf is an absorbing
  // state: a NUTS chain that reaches it does not move again.  On
  // gcse_n_group this can stop 2 of 4 chains (max rhat 3.09).  Warmup decides
  // if a chain reaches that state, so this model also uses the capacitance
  // form.  The two forms give the same target.
  vector integrated_loglik_g(vector Y, vector mu_fixed, real sigma,
                             matrix Lm,
                             vector Z_1_1, vector Z_1_2,
                             array[] int subj_size, array[,] int subj_obs,
                             int N_1, int M_1, real log_2pi) {
    vector[N_1] llg;
    real inv_s2 = 1.0 / square(sigma);
    for (g in 1:N_1) {
      int ng = subj_size[g];
      matrix[ng, M_1] Z_g;
      vector[ng] rg;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Z_g[i, 1] = Z_1_1[n];
        Z_g[i, 2] = Z_1_2[n];
        rg[i]     = Y[n] - mu_fixed[n];
      }
      matrix[ng, M_1] W = Z_g * Lm;
      matrix[M_1, M_1] B = add_diag(inv_s2 * crossprod(W), 1.0);
      matrix[M_1, M_1] LB = cholesky_decompose(B);
      vector[M_1] u = W' * rg;
      real qb = dot_self(mdivide_left_tri_low(LB, u));
      real quad = inv_s2 * (dot_self(rg) - inv_s2 * qb);
      real logdetV = 2 * ng * log(sigma) + 2 * sum(log(diagonal(LB)));
      llg[g] = -0.5 * (ng * log_2pi + logdetV + quad);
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
  int prior_only;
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
  real log_2pi = log(2 * pi());
}
parameters {
  vector[Kc] b;
  real Intercept;
  real<lower=0> sigma;
  vector<lower=0>[M_1] sd_1;
  cholesky_factor_corr[M_1] L_1;
}
transformed parameters {
  real lprior = 0;
  lprior += student_t_lpdf(Intercept | 3, -0.1, 2.5);
  lprior += student_t_lpdf(sigma | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 2 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
}
model {
  matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
  vector[N] mu_fixed = Intercept + Xc * b;
  vector[N_1] log_lik_g = integrated_loglik_g(
    Y, mu_fixed, sigma, Lm, Z_1_1, Z_1_2,
    subj_size, subj_obs, N_1, M_1, log_2pi);
  if (!prior_only) target += dot_product(subj_w, log_lik_g);
  target += lprior;
}
generated quantities {
  vector[N_1] log_lik_g;
  {
    matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
    vector[N] mu_fixed = Intercept + Xc * b;
    log_lik_g = integrated_loglik_g(
      Y, mu_fixed, sigma, Lm, Z_1_1, Z_1_2,
      subj_size, subj_obs, N_1, M_1, log_2pi);
  }
}
