// posteriordb lsat (per-respondent group-level-parameter 1PL).
// Extended with:
//   - weights[N] for the LOO fold refit (held-out obs set to 0)
//   - mixis flag for Silva-Zanella aggregate proposal (method_extras)
//   - log_lik in generated quantities (PSIS-LOO)
//
// LOO unit: per respondent (j = 1..N), conditional on theta_j.
// log_lik_vec[j] = sum_{k=1..T} bernoulli_logit_lpmf(r[k, j] | beta*theta_j - alpha[k])

data {
  int<lower=0> N; // 1000, number of students
  int<lower=0> R; // 32, number of patterns of results: 2^T
  int<lower=0> T; // 5, number of questions
  array[R] int<lower=0> culm;
  array[R, T] int<lower=0> response;
  // ── LOO / mixIS extensions ──────────────────────────────────────────
  vector<lower=0>[N] weights;
  int<lower=0, upper=1> mixis;
}
transformed data {
  array[T, N] int r;
  vector[N] ones;

  for (j in 1 : culm[1]) {
    for (k in 1 : T) {
      r[k, j] = response[1, k];
    }
  }
  for (i in 2 : R) {
    for (j in (culm[i - 1] + 1) : culm[i]) {
      for (k in 1 : T) {
        r[k, j] = response[i, k];
      }
    }
  }
  for (i in 1 : N) {
    ones[i] = 1.0;
  }
}
parameters {
  array[T] real alpha;
  vector[N] theta;
  real<lower=0> beta;
}
model {
  // priors
  alpha ~ normal(0, 100.);
  theta ~ normal(0, 1);
  beta ~ normal(0.0, 100.);

  // per-respondent log_lik (sum over T questions; conditional on theta_j)
  vector[N] log_lik_vec;
  for (j in 1 : N) {
    log_lik_vec[j] = 0;
    for (k in 1 : T) {
      log_lik_vec[j] += bernoulli_logit_lpmf(r[k, j] | beta * theta[j] - alpha[k]);
    }
  }

  // likelihood: weighted target (LOO) or Silva-Zanella aggregate (mixIS)
  // Likelihood (see Mh_data-Mh_model.stan for the derivation).
  // The mixis branch keeps `log p(y|θ)` and adds `log_sum_exp(−log_lik)`;
  // dropping the first term or flipping the sign biases mixIS.
  target += dot_product(weights, log_lik_vec);
  if (mixis == 1) {
    target += log_sum_exp(-log_lik_vec);
  }
}
generated quantities {
  real mean_alpha = mean(alpha);
  array[T] real a;
  for (t in 1 : T) {
    a[t] = alpha[t] - mean_alpha;
  }
  // ── PSIS-LOO log_lik (recomputed since model-block vec is local) ─────
  vector[N] log_lik;
  for (j in 1 : N) {
    log_lik[j] = 0;
    for (k in 1 : T) {
      log_lik[j] += bernoulli_logit_lpmf(r[k, j] | beta * theta[j] - alpha[k]);
    }
  }
}
