// posteriordb mcycle_gp-accel_gp (brms 2.10.0 generated, normal with GP on mu and sigma).
// Extended with weights[N] + mixis + log_lik in generated quantities.
// LOO unit: per observation (n = 1..N).
// generated with brms 2.10.0
functions {
  /* compute a latent Gaussian process */
  vector gp(array[] vector x, real sdgp, vector lscale, vector zgp) {
    int Dls = rows(lscale);
    int N = size(x);
    matrix[N, N] cov;
    if (Dls == 1) {
      cov = gp_exp_quad_cov(x, sdgp, lscale[1]);
    } else {
      cov = gp_exp_quad_cov(x[ : , 1], sdgp, lscale[1]);
      for (d in 2 : Dls) {
        cov = cov .* gp_exp_quad_cov(x[ : , d], 1, lscale[d]);
      }
    }
    for (n in 1 : N) {
      cov[n, n] += 1e-12;
    }
    return cholesky_decompose(cov) * zgp;
  }

  /* Spectral density for Gaussian process */
  vector spd_cov_exp_quad(array[] vector x, real sdgp, vector lscale) {
    int NB = dims(x)[1];
    int D = dims(x)[2];
    int Dls = rows(lscale);
    vector[NB] out;
    if (Dls == 1) {
      real constant = square(sdgp) * (sqrt(2 * pi()) * lscale[1]) ^ D;
      real neg_half_lscale2 = -0.5 * square(lscale[1]);
      for (m in 1 : NB) {
        out[m] = constant * exp(neg_half_lscale2 * dot_self(x[m]));
      }
    } else {
      real constant = square(sdgp) * sqrt(2 * pi()) ^ D * prod(lscale);
      vector[Dls] neg_half_lscale2 = -0.5 * square(lscale);
      for (m in 1 : NB) {
        out[m] = constant * exp(dot_product(neg_half_lscale2, square(x[m])));
      }
    }
    return out;
  }
  /* compute an approximate latent Gaussian process */
  vector gpa(matrix X, real sdgp, vector lscale, vector zgp,
             array[] vector slambda) {
    vector[cols(X)] diag_spd = sqrt(spd_cov_exp_quad(slambda, sdgp, lscale));
    return X * (diag_spd .* zgp);
  }
}
data {
  int<lower=1> N;
  vector[N] Y;
  int<lower=1> Kgp_1;
  int<lower=1> Dgp_1;
  int<lower=1> NBgp_1;
  matrix[N, NBgp_1] Xgp_1;
  array[NBgp_1] vector[Dgp_1] slambda_1;
  int<lower=1> Kgp_sigma_1;
  int<lower=1> Dgp_sigma_1;
  int<lower=1> NBgp_sigma_1;
  matrix[N, NBgp_sigma_1] Xgp_sigma_1;
  array[NBgp_sigma_1] vector[Dgp_sigma_1] slambda_sigma_1;
  int prior_only;
  // ── LOO / mixIS extensions ──────────────────────────────────────────
  vector<lower=0>[N] weights;
  int<lower=0, upper=1> mixis;
}
transformed data {

}
parameters {
  real Intercept;
  real<lower=0> sdgp_1;
  real<lower=0> lscale_1;
  vector[NBgp_1] zgp_1;
  real Intercept_sigma;
  real<lower=0> sdgp_sigma_1;
  real<lower=0> lscale_sigma_1;
  vector[NBgp_sigma_1] zgp_sigma_1;
}
transformed parameters {
  vector<lower=0>[Kgp_1] vsdgp_1;
  array[Kgp_1] vector<lower=0>[1] vlscale_1;
  vector<lower=0>[Kgp_sigma_1] vsdgp_sigma_1;
  array[Kgp_sigma_1] vector<lower=0>[1] vlscale_sigma_1;
  vsdgp_1[1] = sdgp_1;
  vlscale_1[1, 1] = lscale_1;
  vsdgp_sigma_1[1] = sdgp_sigma_1;
  vlscale_sigma_1[1, 1] = lscale_sigma_1;
}
model {
  vector[N] mu = Intercept + rep_vector(0, N)
                 + gpa(Xgp_1, vsdgp_1[1], vlscale_1[1], zgp_1, slambda_1);
  vector[N] sigma_v = Intercept_sigma + rep_vector(0, N)
                      + gpa(Xgp_sigma_1, vsdgp_sigma_1[1], vlscale_sigma_1[1],
                            zgp_sigma_1, slambda_sigma_1);
  for (n in 1 : N) sigma_v[n] = exp(sigma_v[n]);

  // priors
  target += student_t_lpdf(Intercept | 3, -13, 36);
  target += student_t_lpdf(vsdgp_1 | 3, 0, 36)
            - 1 * student_t_lccdf(0 | 3, 0, 36);
  target += normal_lpdf(zgp_1 | 0, 1);
  target += inv_gamma_lpdf(vlscale_1[1] | 1.124909, 0.0177);
  target += student_t_lpdf(Intercept_sigma | 3, 0, 10);
  target += student_t_lpdf(vsdgp_sigma_1 | 3, 0, 36)
            - 1 * student_t_lccdf(0 | 3, 0, 36);
  target += normal_lpdf(zgp_sigma_1 | 0, 1);
  target += inv_gamma_lpdf(vlscale_sigma_1[1] | 1.124909, 0.0177);

  // per-obs log_lik
  vector[N] log_lik_vec;
  for (n in 1 : N) log_lik_vec[n] = normal_lpdf(Y[n] | mu[n], sigma_v[n]);

  // Likelihood (see Mh_data-Mh_model.stan for the derivation).
  // The mixis branch keeps `log p(y|θ)` and adds `log_sum_exp(−log_lik)`;
  // dropping the first term and flipping the sign gives ~−281 nat mixIS
  // bias on this cell.
  if (!prior_only) {
    target += dot_product(weights, log_lik_vec);
    if (mixis == 1) {
      target += log_sum_exp(-log_lik_vec);
    }
  }
}
generated quantities {
  real b_Intercept = Intercept;
  real b_sigma_Intercept = Intercept_sigma;
  // ── PSIS-LOO log_lik ─────────────────────────────────────────────────
  vector[N] log_lik;
  {
    vector[N] mu_ll = Intercept + rep_vector(0, N)
      + gpa(Xgp_1, vsdgp_1[1], vlscale_1[1], zgp_1, slambda_1);
    vector[N] sigma_ll = Intercept_sigma + rep_vector(0, N)
      + gpa(Xgp_sigma_1, vsdgp_sigma_1[1], vlscale_sigma_1[1],
            zgp_sigma_1, slambda_sigma_1);
    for (n in 1 : N) sigma_ll[n] = exp(sigma_ll[n]);
    for (n in 1 : N) log_lik[n] = normal_lpdf(Y[n] | mu_ll[n], sigma_ll[n]);
  }
}
