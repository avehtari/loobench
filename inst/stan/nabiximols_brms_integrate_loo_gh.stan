// Beta-binomial varying-intercept model (nabiximols): integrated log_lik
// in generated quantities, by moment-matched Gauss-Hermite quadrature
// (bb_gh_marginal.stanfunctions).
//
// Base: nabiximols_brms_w.stan (brms 2.23.1 output for
//   cu | trials(set) ~ group * week + cu_baseline + (1 | id)
// ). Parameters, model block and priors are identical.
//
// Outputs:
//   log_lik[n]   = log p(y_n | y_{j\n}, θ) = log L_full_j - log L_loo_{j,n},
//                  j = J_1[n] (leave-one-observation-out, integrated);
//   log_lik_g[j] = log L_full_j (leave-one-group-out, integrated).
// with L(subset) = ∫ N(r | 0, sd_1) ∏_{k in subset} BB_k(r) dr. For a
// subject with one observation the denominator is 1.
//
// The nodes come from the data (`n_gh`, `gh_x`, `gh_w`: physicists'
// Gauss-Hermite rule, weights summing to sqrt(pi)). The cell's node
// count is `gh_nodes` in the model registry (80). Two moment-matching
// passes. `nabiximols_brms_integrate_loo.stan` computes the same
// quantities with adaptive quadrature (`integrate_1d`); it is for
// timing comparisons.

functions {
  #include bb_gh_marginal.stanfunctions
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
  // Gauss-Hermite rule (physicists' convention)
  int<lower=1> n_gh;
  vector[n_gh] gh_x;
  vector<lower=0>[n_gh] gh_w;
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X without an intercept
  vector[Kc] means_X;  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }

  // Subject -> observation map.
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

  vector[n_gh] gh_lw = log(gh_w);  // log weights
  int n_pass = 2;                  // moment-matching passes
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

  vector[N] log_lik;
  vector[N_1] log_lik_g;
  {
    // Population part of the linear predictor.
    vector[N] mu_fix = rep_vector(0.0, N);
    mu_fix += Intercept + Xc * b;

    // log L_full_j per subject.
    array[N_1] real log_L_full;
    for (j in 1:N_1) {
      int Kj = subj_size[j];
      vector[Kj] eta_j;
      vector[Kj] Z_j;
      array[Kj] int y_j;
      array[Kj] int t_j;
      for (k in 1:Kj) {
        int n = subj_obs[j, k];
        eta_j[k] = mu_fix[n];
        Z_j[k]   = Z_1_1[n];
        y_j[k]   = Y[n];
        t_j[k]   = trials[n];
      }
      log_L_full[j] = bb_gh_logmarg(eta_j, Z_j, y_j, t_j, sd_1[1], phi,
                                    gh_x, gh_lw, n_pass);
      log_lik_g[j] = log_L_full[j];
    }

    // log_lik[n] = log L_full_j - log L_loo_{j,n}.
    for (n in 1:N) {
      int j  = J_1[n];
      int Kj = subj_size[j];
      if (Kj == 1) {
        log_lik[n] = log_L_full[j];
      } else {
        int Kloo = Kj - 1;
        vector[Kloo] eta_l;
        vector[Kloo] Z_l;
        array[Kloo] int y_l;
        array[Kloo] int t_l;
        int kk = 0;
        for (k in 1:Kj) {
          int m = subj_obs[j, k];
          if (m != n) {
            kk += 1;
            eta_l[kk] = mu_fix[m];
            Z_l[kk]   = Z_1_1[m];
            y_l[kk]   = Y[m];
            t_l[kk]   = trials[m];
          }
        }
        log_lik[n] = log_L_full[j]
                     - bb_gh_logmarg(eta_l, Z_l, y_l, t_l, sd_1[1], phi,
                                     gh_x, gh_lw, n_pass);
      }
    }
  }
}
