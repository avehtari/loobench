// posteriordb Mh (BPA capture-recapture, heterogeneity model).
// Extended with weights[M] + mixis + log_lik in generated quantities.
//
// LOO unit: per individual (i = 1..M), augmented data set.
// log_lik_vec[i] = bernoulli_lpmf(1|omega) + binomial_logit_lpmf(y[i]|T, eps[i])   if y[i]>0
//                = log_sum_exp( bernoulli_lpmf(1|omega) + binomial_logit_lpmf(0|T, eps[i]),
//                               bernoulli_lpmf(0|omega) )                          if y[i]==0
// (Marginalized over the latent presence indicator z_i.)

data {
  int<lower=0> M; // Size of augumented data set
  int<lower=0> T; // Number of sampling occasions
  array[M] int<lower=0, upper=T> y; // Capture-history matrix (per-individual count)
  // ── LOO / mixIS extensions ──────────────────────────────────────────
  vector<lower=0>[M] weights;
  int<lower=0, upper=1> mixis;
}
transformed data {
  int<lower=0> C; // Size of observed data set

  C = 0;
  for (i in 1 : M) {
    if (y[i] > 0) {
      C = C + 1;
    }
  }
}
parameters {
  real<lower=0, upper=1> omega; // Inclusion probability
  real<lower=0, upper=1> mean_p; // Mean detection probability
  real<lower=0, upper=5> sigma;
  vector[M] eps_raw;
}
transformed parameters {
  vector[M] eps = logit(mean_p) + sigma * eps_raw;
}
model {
  // priors (uniform on omega, mean_p, sigma implicit)
  eps_raw ~ normal(0, 1);

  // per-individual log_lik (marginalized over z_i)
  vector[M] log_lik_vec;
  for (i in 1 : M) {
    if (y[i] > 0) {
      log_lik_vec[i] = bernoulli_lpmf(1 | omega)
                       + binomial_logit_lpmf(y[i] | T, eps[i]);
    } else {
      log_lik_vec[i] = log_sum_exp(
        bernoulli_lpmf(1 | omega) + binomial_logit_lpmf(0 | T, eps[i]),
        bernoulli_lpmf(0 | omega));
    }
  }

  // Likelihood:
  //   Always add the (possibly-weighted) data likelihood
  //   `Σᵢ wᵢ · log p(yᵢ|θ)`.  For mixIS (full data, wᵢ=1) also add
  //   the Silva-Zanella mixture term `log Σᵢ exp(−log_lik_i)` so that
  //   the joint target is proportional to the LOO mixture proposal
  //     q_common(θ) ∝ (1/N) Σᵢ p(θ) p(y₋ᵢ|θ)
  //                ∝ p(θ) p(y|θ) · Σᵢ exp(−log_lik(yᵢ|θ)) / N
  //   in log-space (the `−log N` is a constant absorbed by the
  //   normalizing constant of Stan's target).
  //
  // Do not replace the likelihood with `−log_sum_exp(−log_lik_vec)`
  // (wrong sign and no `log p(y|θ)` term): that target is proportional
  // to `p(θ) / Σᵢ exp(−log_lik_i)`, not q_common, and gives ~−270 nat
  // mixIS bias on this cell.
  target += dot_product(weights, log_lik_vec);
  if (mixis == 1) {
    target += log_sum_exp(-log_lik_vec);
  }
}
generated quantities {
  array[M] int<lower=0, upper=1> z;
  int<lower=C> N;
  // ── PSIS-LOO log_lik ─────────────────────────────────────────────────
  vector[M] log_lik;

  for (i in 1 : M) {
    if (y[i] > 0) {
      z[i] = 1;
    } else {
      real qT;
      qT = inv_logit(-eps[i]) ^ T;
      z[i] = bernoulli_rng(omega * qT / (omega * qT + (1 - omega)));
    }
  }
  N = sum(z);

  for (i in 1 : M) {
    if (y[i] > 0) {
      log_lik[i] = bernoulli_lpmf(1 | omega)
                   + binomial_logit_lpmf(y[i] | T, eps[i]);
    } else {
      log_lik[i] = log_sum_exp(
        bernoulli_lpmf(1 | omega) + binomial_logit_lpmf(0 | T, eps[i]),
        bernoulli_lpmf(0 | omega));
    }
  }
}
