// Student-t LMM (sleepstudy with Student-t errors), per-obs LOO log_lik
// via a moment-matched 2-D tensor-product Gauss-Hermite rule.  The rule
// uses one node set for a subject's full and leave-one-out integrals.
//
// The alternative is a nested 2-D adaptive Gauss-Kronrod rule
// (integrate_1d inside integrate_1d).  The three `integrate_1d_*`
// tolerance fields of the `data` block belong to that rule.  This
// program accepts and ignores them, so both rules take the same data.
//
// Reason.  With the nested rule, sleep_t has the largest integration
// cost of all cells: the integrated per-rep wall time is 4300-5500 s.
// Of this, the MCMC is 13.5 s and the nested 2-D adaptive
// Gauss-Kronrod GQ is > 99.5 % (18.2 ms per 2-D integral,
// 2.95 s per draw).
//
// This rule differs from the nested rule in two independent parts.
//
// (1) Moment-matched placement (not prior-centered, not mode-centered).
//     Max |err| in nat against a converged nested high-accuracy value
//     (5 draws x 18 subjects), measured in R:
//
//       rule                          evals   max |err|
//       prior-centered GH, n=80         6400   3.1e-01
//       mode-centered, HESSIAN scale     any   FAILS on 45.6 % of integrals
//       mode-centered, FISHER scale     6406   9.3e-04
//       moment-matched, 2 passes       7200   7.2e-04   <- this rule
//
//     The Hessian failure is a property of the model.  For Student-t,
//       d2/deta2 log t = (nu+1)(r^2 - nu sigma^2)/(nu sigma^2 + r^2)^2
//     is positive when r^2 > nu sigma^2.  The log-likelihood is thus
//     convex at the outliers that the model is designed for, and Newton
//     is "essentially uncontrolled and not guaranteed to
//     converge" (Hartmann & Vanhatalo 2019, Stat Comput 29:753-773).
//     Their Fisher-information remedy works here and has 330x smaller
//     error than prior-centering at equal cost.  Moment matching has a
//     smaller error again and needs no derivatives.
//
//     Warning: a Laplace approximation is not sufficient here.  The
//     integrand is multimodal: it has 1 local maximum in only 16 of
//     180 (draw, subject) cases, median ~4, up to 16.  The heavy tails
//     cause this (posterior nu median 2.76, range 1.6-6.1).  Each rule
//     in the table places a wide, well-centered grid over the
//     multimodal mass; none approximates a single peak.  For this
//     reason the rule needs ~3600-7200 nodes, not a few hundred.
//
// (2) Node reuse across the LOO integrals of a subject (the larger
//     gain).  The nested rule runs a new adaptive 2-D integration for
//     each of the 1 + n_g subsets of a subject.  With a fixed node set,
//     the program evaluates the per-observation log-densities once per
//     node into LP[node, obs], and then
//       log L_full    = log_sum_exp(base + rowSums(LP))
//       log L_loo,i   = log_sum_exp(base + rowSums(LP) - LP[, i])
//     All 9 integrals thus come from one pass over the nodes.  Measured:
//     9x fewer evaluations at equal accuracy.
//
//     Together, ~57 600 per-observation density evaluations per subject
//     against ~1.3 M for the nested rule, about 20x fewer.  The constant
//     factor determines the wall-time gain.
//
// Accuracy vs the converged nested high-accuracy value (outer/inner
// reltol 1e-6/1e-7), measured at half the node count of this program:
//   n_gh = 60, n_pass = 2 : max |d log_lik| 5.2e-04, |d cell| 1.8e-05
// The program uses n_gh = 120 nodes per dimension (transformed data).
// For comparison: the nested rule at tolerance 1e-4/1e-5 is 3.4e-03
// from the same high-accuracy value on per-obs log_lik, and a tighter
// tolerance does not decrease this.  The error of this rule is thus
// smaller than the numerical error of the nested rule.
//
// Warning: the two rules give different numbers.  Every sleep_t arm
// that evaluates the integrated marginal must use the same rule in
// the method arms and in the reference.

functions {
#include gauss_hermite.stanfunctions

  real logm1(real y) { return log(y - 1.0); }
  vector logm1(vector y) { return log(y - 1.0); }
  real expp1(real y) { return exp(y) + 1.0; }
  vector expp1(vector y) { return exp(y) + 1.0; }
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    return transpose(diag_pre_multiply(SD, L) * z);
  }

  /* One subject, one pass over the nodes.  Returns
       [log L_full, log L_loo_1, ..., log L_loo_ng].

     theta_g = (s1*z1,  s2*(rho*z1 + sqrt(1-rho^2)*z2))
     eta_i   = mu_i + Z1_i*theta_g1 + Z2_i*theta_g2

     Substitution z = m + sqrt(2) C x, so dz = 2 |det C| dx, and the
     prior N(z|0,I_2) is added explicitly at each node. */
  vector t_gh_subject(vector y, vector mu, vector Z1, vector Z2,
                      real nu, real sigma, real s1, real s2, real rho,
                      data vector gx1, data vector gx2, data vector glw,
                      data int n_pass) {
    int ng = num_elements(y);
    int Q = num_elements(gx1);
    real sqrt2 = sqrt(2.0);
    real log2pi = log(2 * pi());
    real srho = sqrt(1 - square(rho));
    vector[2] m = rep_vector(0.0, 2);
    matrix[2, 2] C = identity_matrix(2);
    matrix[Q, ng] LP;
    vector[Q] lt;
    vector[Q] z1v;
    vector[Q] z2v;
    real val = negative_infinity();
    for (p in 1 : n_pass) {
      real ldet = log(C[1, 1] * C[2, 2]);   // C is lower-triangular
      for (q in 1 : Q) {
        real z1 = m[1] + sqrt2 * C[1, 1] * gx1[q];
        real z2 = m[2] + sqrt2 * (C[2, 1] * gx1[q] + C[2, 2] * gx2[q]);
        real th1 = s1 * z1;
        real th2 = s2 * (rho * z1 + srho * z2);
        real acc = 0;
        z1v[q] = z1;
        z2v[q] = z2;
        for (i in 1 : ng) {
          LP[q, i] = student_t_lpdf(y[i] | nu,
                                    mu[i] + Z1[i] * th1 + Z2[i] * th2,
                                    sigma);
          acc += LP[q, i];
        }
        lt[q] = glw[q] + square(gx1[q]) + square(gx2[q])
                + log(2.0) + ldet
                - 0.5 * (square(z1) + square(z2)) - log2pi + acc;
      }
      val = log_sum_exp(lt);
      if (p < n_pass) {
        vector[Q] w = exp(lt - val);
        w = w / sum(w);
        real m1 = dot_product(w, z1v);
        real m2 = dot_product(w, z2v);
        vector[Q] d1 = z1v - m1;
        vector[Q] d2 = z2v - m2;
        real v11 = dot_product(w, square(d1));
        real v22 = dot_product(w, square(d2));
        real v12 = dot_product(w, d1 .* d2);
        if (is_nan(v11) || is_nan(v22) || is_nan(v12)
            || v11 <= 0 || v22 <= 0 || (v11 * v22 - v12 * v12) <= 0) {
          break;
        }
        C = cholesky_decompose([[v11, v12], [v12, v22]]);
        m[1] = m1;
        m[2] = m2;
      }
    }
    vector[1 + ng] out;
    out[1] = val;
    for (i in 1 : ng) {
      out[1 + i] = log_sum_exp(lt - LP[ : , i]);
    }
    return out;
  }
}

data {
  int<lower=1> N;
  vector[N] Y;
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

  // Adaptive Gauss-Kronrod control parameters (all data, so a caller can
  // change them without a recompile, e.g. in standalone GQ runs).
  real<lower=0> integrate_1d_reltol;        // outer relative tolerance
  real<lower=0> inner_integrate_1d_reltol;  // inner relative tolerance
  int<lower=0>  integrate_1d_max_depth;     // shared max bisection depth
                                            // (math default = 15)
  // 0: every subject. g > 0: subject g only; the other entries of
  // log_lik and log_lik_g are NaN. A fold refit needs one subject.
  int<lower=0, upper=N_1> int_group;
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

  // ── quadrature rule (pure data: built once) ──────────────────────
  // Plain integer literals on their own lines, so that a test script
  // can rewrite them to compare node counts.
  int n_gh = 120;
  int n_pass = 2;
  int Q_gh = n_gh * n_gh;
  matrix[n_gh, 2] gh1 = gh_rule(n_gh);
  // Checks the physicists convention and the high-order moment
  // identity.  Only the moment identity detects wrong weights on the
  // outer nodes; the weight sum stays correct (gauss_hermite.stanfunctions).
  int gh_ok = gh_rule_ok(gh1[, 1], gh1[, 2], 1e-8);
  vector[Q_gh] gh_x1;
  vector[Q_gh] gh_x2;
  vector[Q_gh] gh_lw;
  {
    int q = 0;
    for (ii in 1:n_gh) {
      for (jj in 1:n_gh) {
        q += 1;
        gh_x1[q] = gh1[ii, 1];
        gh_x2[q] = gh1[jj, 1];
        gh_lw[q] = gh1[ii, 2] + gh1[jj, 2];
      }
    }
  }
}

parameters {
  vector[Kc] b;
  real Intercept;
  real<lower=0> sigma;
  real<lower=1> nu;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
}

transformed parameters {
  matrix[N_1, M_1] r_1;
  vector[N_1] r_1_1;
  vector[N_1] r_1_2;
  real lprior = 0;
  r_1 = scale_r_cor(z_1, sd_1, L_1);
  r_1_1 = r_1[, 1];
  r_1_2 = r_1[, 2];
  lprior += student_t_lpdf(Intercept | 3, 303.2, 65.5);
  lprior += student_t_lpdf(sigma | 3, 0, 65.5)
    - 1 * student_t_lccdf(0 | 3, 0, 65.5);
  lprior += gamma_lpdf(nu | 2, 0.1)
    - 1 * gamma_lccdf(1 | 2, 0.1);
  lprior += student_t_lpdf(sd_1 | 3, 0, 65.5)
    - 2 * student_t_lccdf(0 | 3, 0, 65.5);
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
      target += weights[n] * (student_t_lpdf(Y[n] | nu, mu[n], sigma));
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

  // Moment-matched 2-D GH marginal log-likelihoods, one pass over the
  // nodes per subject for the full integral and every leave-one-out
  // integral.
  vector[N]   log_lik;
  vector[N_1] log_lik_g;
  {
    vector[N] mu_fixed = Intercept + Xc * b;
    real rho = L_1[2, 1];
    for (g in 1:N_1) {
      if (int_group > 0 && g != int_group) {
        log_lik_g[g] = not_a_number();
        for (i in 1:subj_size[g]) log_lik[subj_obs[g, i]] = not_a_number();
        continue;
      }
      int ng = subj_size[g];
      vector[ng] y_g;
      vector[ng] mu_g;
      vector[ng] Z1_g;
      vector[ng] Z2_g;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        y_g[i]  = Y[n];
        mu_g[i] = mu_fixed[n];
        Z1_g[i] = Z_1_1[n];
        Z2_g[i] = Z_1_2[n];
      }
      vector[1 + ng] r = t_gh_subject(y_g, mu_g, Z1_g, Z2_g, nu, sigma,
                                      sd_1[1], sd_1[2], rho,
                                      gh_x1, gh_x2, gh_lw, n_pass);
      log_lik_g[g] = r[1];
      for (i in 1:ng) {
        log_lik[subj_obs[g, i]] = r[1] - r[1 + i];
      }
    }
  }
}
