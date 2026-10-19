// posteriordb Mth (BPA capture-recapture, Mt+heterogeneity, no behavior).
// Extended with weights[M] + mixis + log_lik in generated quantities.

data {
  int<lower=0> M;
  int<lower=0> T;
  array[M, T] int<lower=0, upper=1> y;
  // ── LOO / mixIS extensions ──────────────────────────────────────────
  vector<lower=0>[M] weights;
  int<lower=0, upper=1> mixis;
}
transformed data {
  array[M] int<lower=0, upper=T> s;
  int<lower=0, upper=M> C;

  C = 0;
  for (i in 1 : M) {
    s[i] = sum(y[i]);
    if (s[i] > 0) {
      C = C + 1;
    }
  }
}
parameters {
  real<lower=0, upper=1> omega;
  array[T] real<lower=0, upper=1> mean_p;
  real<lower=0, upper=5> sigma;
  vector[M] eps_raw;
}
transformed parameters {
  vector[M] eps = sigma * eps_raw;
  array[T] real mean_lp = logit(mean_p);
  matrix[M, T] logit_p;

  for (j in 1 : T) {
    logit_p[ : , j] = mean_lp[j] + eps;
  }
}
model {
  // priors
  eps_raw ~ normal(0, 1);

  // per-individual log_lik (marginalized over z_i)
  vector[M] log_lik_vec;
  for (i in 1 : M) {
    if (s[i] > 0) {
      log_lik_vec[i] = bernoulli_lpmf(1 | omega)
                       + bernoulli_logit_lpmf(y[i] | logit_p[i]);
    } else {
      log_lik_vec[i] = log_sum_exp(
        bernoulli_lpmf(1 | omega) + bernoulli_logit_lpmf(y[i] | logit_p[i]),
        bernoulli_lpmf(0 | omega));
    }
  }

  // likelihood: weighted target (LOO) or Silva-Zanella aggregate (mixIS)
  // Likelihood (see Mh_data-Mh_model.stan for the full derivation):
  //   - weighted data likelihood always
  //   - additionally log Σᵢ exp(−log_lik_i) when mixis==1
  // Flipping the sign of `log_sum_exp` and dropping the `p(y|θ)` term
  // gives ~−460 nat mixIS bias on this cell.
  target += dot_product(weights, log_lik_vec);
  if (mixis == 1) {
    target += log_sum_exp(-log_lik_vec);
  }
}
generated quantities {
  matrix<lower=0, upper=1>[M, T] p = inv_logit(logit_p);
  array[M] int<lower=0, upper=1> z;
  int<lower=C> N;
  // ── PSIS-LOO log_lik ─────────────────────────────────────────────────
  vector[M] log_lik;

  for (i in 1 : M) {
    if (s[i] > 0) {
      z[i] = 1;
    } else {
      real pr = prod(rep_vector(1, T) - p[i]');
      z[i] = bernoulli_rng(omega * pr / (omega * pr + (1 - omega)));
    }
  }
  N = sum(z);

  for (i in 1 : M) {
    if (s[i] > 0) {
      log_lik[i] = bernoulli_lpmf(1 | omega)
                   + bernoulli_logit_lpmf(y[i] | logit_p[i]);
    } else {
      log_lik[i] = log_sum_exp(
        bernoulli_lpmf(1 | omega) + bernoulli_logit_lpmf(y[i] | logit_p[i]),
        bernoulli_lpmf(0 | omega));
    }
  }
}
