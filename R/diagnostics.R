## diagnostics.R --- importance-sampling diagnostics and MCSE.
##
## This file holds every diagnostic and every MCSE of the package. An
## estimator module must not define one of its own. This includes
## `.lb_mcse_log_mean_exp()` (the loo Eq. 6 MCSE with uniform weights,
## used by `brute`), `.lb_dup_mcse_weighted_lme()` (the loo Eq. 6
## formula itself, which that function and `.lb_mcse_iwmm()` of
## `R/est_bridge.R` share; the weights are the difference),
## `.lb_ij_reff()` (the `ess_basic` relative
## efficiency of an influence series, which [ij_total_mcse()] and the
## per-fold bridge IJ terms share) and `.lb_es_ess_chains()` (the
## chain-major `ess_mean` call that the MCSE and diagnostic functions
## of this file and of `R/est_bridge.R` share; each caller keeps its own
## fallback).
##
## PSIS and the Pareto-k diagnostic are those of Vehtari et al. (2024).
## The conventions of this file:
##
##   * Pareto-k convention: every call uses `r_eff = 1, tail = "right"`
##     (or `are_log_weights = TRUE` for log-weight input).  The
##     alternative (`tail = "both"`, `r_eff` auto) mixes the left tail of
##     zeros with an autocorrelation-shortened tail length and is not
##     comparable across methods.
##   * `k_w` is the Pareto-k of the weights; `k_F` is the functional
##     Pareto-k of the elpd-relevant integrand `w_s * p(y_i | theta_s)`.
##     The audit `%flag` of `psis_mm` reads the post-MM `k_w` on the
##     folds where MM ran and `k_psis` on the other folds; `k_F` is not
##     part of it.
##   * The GPD fit of every truncGPD output must run on the raw,
##     un-smoothed summand.  Pareto smoothing replaces the top-M order
##     statistics with their GPD expectations, which biases the Pareto-k
##     down and removes the tail information.
##   * The cell-total MCSE of the PSIS family is the covariance-aware
##     infinitesimal jackknife.  The per-fold RSS drops the cross-fold
##     covariance of the shared global-theta draws and understates by
##     1.4 to 2 times.

# ── Pareto-k ─────────────────────────────────────────────────────────

#' Pareto-k of an importance-sampling summand
#'
#' The project's one Pareto-k call.  It fixes the convention:
#' `r_eff = 1`, right tail, on the raw (un-smoothed) summand.
#'
#' Thresholds: `> 0.7` for PSIS-smoothed and post-MM smoothed weights
#' (the loo and brms convention), `>= 0.5` for un-smoothed weights.  The
#' audit applies `> 0.7` uniformly.
#'
#' @param x numeric vector.  Either the summand itself (weights `w_s`,
#'   the functional `w_s * lik_s`, or `lik_s`), or log weights when
#'   `are_log_weights = TRUE`.
#' @param r_eff relative efficiency; keep the default 1.
#' @param tail `"right"`, `"left"` or `"both"`; keep the default.
#' @param are_log_weights logical; `TRUE` when `x` holds log weights.
#' @return the Pareto-k estimate, or `NA_real_` when the fit fails or the
#'   input is degenerate.
#' @examples
#' set.seed(1)
#' pareto_k(exp(rt(4000, df = 3)))
#' @export
pareto_k <- function(x, r_eff = 1, tail = "right", are_log_weights = FALSE) {
  x <- as.numeric(x)
  if (!length(x) || any(!is.finite(x))) return(NA_real_)
  if (!are_log_weights && all(x == 0)) return(NA_real_)
  kh <- tryCatch(
    suppressWarnings(posterior::pareto_khat(
      x, r_eff = r_eff, tail = tail, are_log_weights = are_log_weights)),
    error = function(e) NA_real_)
  ## `posterior::pareto_khat` returns a bare numeric in some versions and
  ## a list with `$khat` in others.
  if (is.list(kh)) as.numeric(kh$khat) else as.numeric(kh)
}

# ── The shared chain-aware ESS block ─────────────────────────────────

#' `posterior::ess_mean()` of one vector, with the MCMC autocorrelation
#'
#' The vector goes in as `n_chains` chain-major chains of equal length
#' when the chain count divides its length, and as one chain otherwise.
#' Any failure, including a chain count that is `NA`, gives `NA_real_`.
#'
#' This is the shared part only.  Every caller keeps its own fallback
#' (1, the draw count, or `NA`) and its own transformation of the ESS.
#'
#' @param x numeric vector, chain-major (chain 1's draws first).
#' @param n_chains integer chain count.
#' @return the ESS, or `NA_real_`.
#' @noRd
.lb_es_ess_chains <- function(x, n_chains = 1L) {
  n <- length(x)
  n_ch <- suppressWarnings(as.integer(n_chains))
  tryCatch({
    if (n_ch > 1L && n %% n_ch == 0L)
      as.numeric(posterior::ess_mean(matrix(x, n %/% n_ch, n_ch)))
    else as.numeric(posterior::ess_mean(x))
  }, error = function(e) NA_real_)
}

# ── Per-obs r_eff and the r_eff correction of a loo Eq. 6 MCSE ───────

#' Per-obs relative efficiency of the likelihood, ESS(lik_i) / S.
#'
#' The likelihood is
#' stabilized by its own maximum (ESS is scale-invariant) and the result
#' is clamped to `[1e-3, 1]` to stop a pathological ESS from making
#' the MCSE too large.  Used for the MCSE only, never for the PSIS tail length.
#'
#' @param ll S by N matrix of log-likelihood draws, chains stacked
#'   (chain 1 first).
#' @param n_chains integer chain count.
#' @return numeric vector of length N.
#' @noRd
reff_per_obs <- function(ll, n_chains = 1L) {
  ll <- as.matrix(ll)
  s_full <- nrow(ll)
  n <- ncol(ll)
  n_ch <- if (is.null(n_chains) || !is.finite(n_chains) || n_chains < 1L)
            1L else as.integer(n_chains)
  vapply(seq_len(n), function(i) {
    ll_i <- ll[, i]
    if (!all(is.finite(ll_i))) return(1.0)
    lik_i <- exp(ll_i - max(ll_i))
    ess <- .lb_es_ess_chains(lik_i, n_ch)
    r_eff <- if (is.finite(ess) && ess > 0) ess / s_full else 1.0
    max(min(r_eff, 1.0), 1e-3)
  }, numeric(1))
}

#' r_eff-correct a loo Eq. 6 (`r_eff = 1`) MCSE for MCMC autocorrelation.
#'
#' Inverts the log-normal moment match to recover the relative variance
#' from the `r_eff = 1` plug-in, rescales by `1 / r_eff` and maps back to
#' a log-scale MCSE:
#' `rel_var_r1 = exp(mcse_r1^2) - 1`; `rel_var_re = rel_var_r1 / r_eff`;
#' `mcse_re = sqrt(log(1 + rel_var_re))`.
#'
#' Two failure values: `na_on_fail = TRUE` returns `NA_real_` (the PSIS
#' columns), and `na_on_fail = FALSE` returns the uncorrected input
#' unchanged (the moment-matching columns, which keep no `_reff1`
#' fallback column and must not lose a finite plug-in).
#'
#' @param mcse_r1 numeric vector of `r_eff = 1` MCSE plug-ins.
#' @param r_eff numeric vector, recycled.
#' @param na_on_fail logical; see above.
#' @return numeric vector of the same length as `mcse_r1`.
#' @noRd
reff_correct_mcse <- function(mcse_r1, r_eff, na_on_fail = TRUE) {
  mcse_r1 <- as.numeric(mcse_r1)
  r_eff <- rep_len(as.numeric(r_eff), length(mcse_r1))
  vapply(seq_along(mcse_r1), function(i) {
    m <- mcse_r1[i]
    re <- r_eff[i]
    fail <- if (na_on_fail) NA_real_ else m
    if (!is.finite(m) || m <= 0) return(fail)
    if (!is.finite(re) || re <= 0) return(fail)
    ## `log1p` and `expm1`: a plug-in near zero keeps every digit. The
    ## form `log(1 + (exp(m^2) - 1) / re)` returns 0 for m below 1e-8.
    v <- log1p(expm1(m^2) / re)
    if (!is.finite(v) || v < 0) return(fail)
    sqrt(v)
  }, numeric(1))
}

#' MCSE of `log(sum_s w_s exp(log_g_s))` by loo Eq. 6
#'
#' The shared formula of the two log-mean-exp MCSEs of the package:
#' the rescaling by `max(log_g)`, the weighted expectation, the `r_eff`
#' of `log_g`, the weighted plug-in variance, and the log-normal moment
#' match `log(1 + var_epd / e_epd^2)`.
#'
#' Two weight cases, which keep their own arithmetic:
#'
#' * `w = NULL`, uniform `w_s = 1/S` ([.lb_mcse_log_mean_exp()]):
#'   `e_epd = mean(g)` and `var_epd = sum((g - e_epd)^2) / (S^2 r_eff)`.
#' * `w` a normalized weight vector ([.lb_mcse_iwmm()]):
#'   `e_epd = sum(w g)` and `var_epd = sum(w^2 (g - e_epd)^2) / r_eff`.
#'
#' Each caller checks its own input and normalizes its own chain count
#' first.  This function returns `NA_real_` for a non-finite maximum, a
#' non-positive expectation and a non-finite variance.
#'
#' @param log_g numeric vector of log values, chain-major.
#' @param w `NULL` for uniform weights, else a normalized weight vector
#'   of the same length as `log_g`.
#' @param n_chains integer chain count, for the `r_eff` of `log_g`.
#' @return the log-scale MCSE, or `NA_real_`.
#' @noRd
.lb_dup_mcse_weighted_lme <- function(log_g, w = NULL, n_chains = 1L) {
  s_draws <- length(log_g)
  max_g <- max(log_g)
  if (!is.finite(max_g)) return(NA_real_)
  ## Rescale by the maximum: the relative variance var_epd / e_epd^2 does
  ## not change when every value is multiplied by one constant. Without
  ## the rescaling, exp() underflows on a fold with an elpd below about
  ## -354 (a large LOGO group), and the result is a wrong value, 0 or NA.
  g <- exp(log_g - max_g)
  e_epd <- if (is.null(w)) mean(g) else sum(w * g)
  if (!is.finite(e_epd) || e_epd <= 0) return(NA_real_)
  r_eff <- .lb_es_ess_chains(log_g, n_chains) / s_draws
  if (!is.finite(r_eff) || r_eff <= 0) r_eff <- 1.0
  var_epd <- if (is.null(w)) sum((g - e_epd)^2) / (s_draws^2 * r_eff)
             else sum(w^2 * (g - e_epd)^2) / r_eff
  if (!is.finite(var_epd) || var_epd < 0) return(NA_real_)
  var_log <- log(1 + var_epd / e_epd^2)
  if (!is.finite(var_log) || var_log < 0) return(NA_real_)
  sqrt(var_log)
}

#' MCSE of `log(mean(exp(x)))` by loo Eq. 6 with uniform weights
#'
#' The draws already come from the target (a fold posterior), so
#' `w_s = 1/S` and
#' `var_epd = sum((lik - E_epd)^2) / (S^2 r_eff)`, mapped to the log
#' scale by the log-normal moment match `log(1 + var_epd / E_epd^2)`.
#' `r_eff` is `ess_mean(log_lik) / S`, on the log scale and reshaped by
#' chains, which is loo's own convention for plain Monte Carlo.
#'
#' This is not the truncGPD MCSE: [truncgpd_mcse()] is the
#' Pareto-corrected one.  `brute` emits both
#' (`R/est_bridge.R` §"Brute force").
#'
#' This is the only definition in the package.
#'
#' @param log_lik numeric S-vector of per-draw log-likelihood values.
#' @param n_chains integer chain count; a count that does not divide `S`
#'   falls back to one chain.
#' @return the log-scale MCSE, or `NA_real_` on a degenerate input.
#' @noRd
.lb_mcse_log_mean_exp <- function(log_lik, n_chains = 1L) {
  log_lik <- as.numeric(log_lik)
  s_draws <- length(log_lik)
  if (!s_draws || any(!is.finite(log_lik))) return(NA_real_)
  n_ch <- as.integer(n_chains)
  if (is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L) n_ch <- 1L
  .lb_dup_mcse_weighted_lme(log_lik, w = NULL, n_chains = n_ch)
}

# ── PSIS-LOO per fold ────────────────────────────────────────────────

#' PSIS-LOO estimate, MCSE and Pareto-k for one fold
#'
#' Calls `loo::loo(ll, r_eff = 1, save_psis = TRUE)` and reads the
#' pointwise `elpd_loo`, the Pareto-k and the `r_eff = 1` MCSE plug-in
#' from it; then it r_eff-corrects the MCSE.
#'
#' The `r_eff` convention is split on purpose: `r_eff = 1` for the PSIS
#' tail length
#' `M = ps_tail_length(S, r_eff)`, and an ESS-based per-obs `r_eff` for
#' the MCSE.  PSIS is independent per fold, so calling this on one fold's
#' column gives the same numbers as a whole-matrix call.
#'
#' @param log_lik numeric S-vector of `log p(y_i | theta_s)` under the
#'   full-data posterior, or an S by N matrix for N folds.
#' @param n_chains integer chain count, for the ESS-based `r_eff`.
#' @return list with `elpd`, `mcse` (r_eff-corrected), `k` (the PSIS
#'   Pareto-k, `k_psis`), `mcse_reff1` (the `r_eff = 1` plug-in) and
#'   `r_eff`.  Scalars for a vector input, vectors of length N for a
#'   matrix input.  `psis_loo` holds the `loo` object, for reuse by
#'   [ij_total_mcse()].
#' @examples
#' set.seed(1)
#' ll <- matrix(rnorm(4000 * 2), 4000, 2)
#' psis_elpd_fold(ll[, 1])$k
#' @export
psis_elpd_fold <- function(log_lik, n_chains = 1L) {
  was_vector <- is.null(dim(log_lik))
  ll <- if (was_vector) matrix(as.numeric(log_lik), ncol = 1L) else as.matrix(log_lik)
  ## The Pareto-k warning is suppressed: `k` is returned, and a per-fold
  ## call would otherwise emit one warning per fold.
  lo <- suppressWarnings(loo::loo(ll, r_eff = 1, save_psis = TRUE))
  elpd <- as.numeric(lo$pointwise[, "elpd_loo"])
  mcse_reff1 <- as.numeric(lo$pointwise[, "mcse_elpd_loo"])
  k <- as.numeric(lo$diagnostics$pareto_k)
  r_eff <- reff_per_obs(ll, n_chains = n_chains)
  mcse <- reff_correct_mcse(mcse_reff1, r_eff, na_on_fail = TRUE)
  list(elpd = elpd, mcse = mcse, k = k, mcse_reff1 = mcse_reff1,
       r_eff = r_eff, psis_loo = lo)
}

# ── Truncated-GPD moments (PSIS paper, standardized scale) ───────────

#' Mean of a standardized Pareto truncated to `[1, y]`.
#' @noRd
trunc_pareto_mean <- function(k, y) {
  if (abs(k - 1) < 1e-3) {
    log(y) / (1 - 1 / y)
  } else {
    (1 / (k - 1)) * (y^(1 - 1 / k) - 1) / (1 - y^(-1 / k))
  }
}

#' Variance of a standardized Pareto truncated to `[1, y]`.
#' @noRd
trunc_pareto_var <- function(k, y) {
  mu <- trunc_pareto_mean(k, y)
  if (abs(k - 0.5) < 1e-3) {
    2 * log(y) / (1 - 1 / y^2) - mu^2
  } else {
    (1 / (2 * k - 1)) * (y^(2 - 1 / k) - 1) / (1 - y^(-1 / k)) - mu^2
  }
}

#' Raw moments `E[tau^m]` of a standardized Pareto truncated to `[1, y]`.
#'
#' For `tau ~ Pareto(1, alpha = 1/k)` truncated to `[1, y]`:
#' `E[tau^m | tau <= y] = (1 / (m k - 1)) (y^(m - 1/k) - 1) / (1 - y^(-1/k))`,
#' with the L'Hopital limit `m log(y) / (1 - y^(-m))` at `k = 1/m`.
#' @noRd
trunc_pareto_raw_moments <- function(k, y, m_max = 4L) {
  if (!is.finite(k) || !is.finite(y) || y <= 1) return(rep(NA_real_, m_max))
  denom <- 1 - y^(-1 / k)
  if (!is.finite(denom) || denom <= 0) return(rep(NA_real_, m_max))
  out <- numeric(m_max)
  for (m in seq_len(m_max)) {
    if (abs(m * k - 1) < 1e-6) {
      out[m] <- m * log(y) / (1 - y^(-m))
    } else {
      num <- y^(m - 1 / k) - 1
      out[m] <- num / ((m * k - 1) * denom)
    }
    if (!is.finite(out[m])) return(rep(NA_real_, m_max))
  }
  out
}

#' Mean and variance of a GPD truncated to `[0, T]`.
#'
#' `tau = 1 + k Y / sigma` is standardized Pareto with `alpha = 1/k`, so
#' `Y <= T` is `tau <= tau_T = 1 + k T / sigma`.  The effective truncation
#' is `tau_eff = min(tau_phys, S^k)`: the smaller of the physical bound
#' and the bound of the largest of S draws sets the truncation.  Then
#' `E(Y | Y <= T) = sigma/k (mu_tau - 1)` and
#' `Var(Y | Y <= T) = (sigma/k)^2 var_tau`.
#'
#' Two details: `tau_phys` has no `^(1/k)`, and a negative `k` (finite
#' upper endpoint, mapping to `alpha > 0` invalid) falls back to the
#' untruncated GPD moments.  Both match `loo::mcse_truncgpd`.
#' @noRd
trunc_gpd_mean_var <- function(k, sigma, t_physical, S) {
  if (!is.finite(k) || !is.finite(sigma) || !is.finite(S) ||
        sigma <= 0 || S <= 1)
    return(list(mu = NA_real_, var = NA_real_, tau_eff = NA_real_,
                truncation_source = NA_character_))
  no_phys <- !is.finite(t_physical) || t_physical <= 0
  ## Exponential limit at small k.
  if (abs(k) < 1e-3) {
    if (no_phys) {
      return(list(mu = sigma, var = sigma^2, tau_eff = NA_real_,
                  truncation_source = "S^k (no physical bound)"))
    }
    a <- t_physical / sigma
    if (a > 700) {
      mu <- sigma
      e2 <- 2 * sigma^2
    } else {
      mu <- sigma * (1 - (1 + a) * exp(-a)) / (1 - exp(-a))
      e2 <- sigma^2 * (2 - (2 + 2 * a + a^2) * exp(-a)) / (1 - exp(-a))
    }
    return(list(mu = mu, var = e2 - mu^2, tau_eff = NA_real_,
                truncation_source = "exponential_limit"))
  }
  if (k < 0) {
    return(list(mu = sigma / (1 - k),
                var = sigma^2 / ((1 - k)^2 * (1 - 2 * k)),
                tau_eff = Inf,
                truncation_source = "none (bounded tail)"))
  }
  tau_sk <- S^k
  if (no_phys) {
    tau_phys <- Inf
    src_base <- "S^k (no physical bound)"
  } else {
    tau_phys <- 1 + k * t_physical / sigma
    src_base <- NA_character_
  }
  if (!is.finite(tau_phys) || tau_phys <= 1) {
    tau_eff <- tau_sk
    src <- if (no_phys) src_base else "S^k (tau_phys not usable)"
  } else if (tau_phys <= tau_sk) {
    tau_eff <- tau_phys
    src <- "physical (y_max informative)"
  } else {
    tau_eff <- tau_sk
    src <- "S^k (y_max too loose)"
  }
  mu_te <- trunc_pareto_mean(k, tau_eff)
  var_te <- trunc_pareto_var(k, tau_eff)
  if (!is.finite(mu_te) || !is.finite(var_te))
    return(list(mu = NA_real_, var = NA_real_, tau_eff = tau_eff,
                truncation_source = src))
  list(mu = (sigma / k) * (mu_te - 1),
       var = (sigma / k)^2 * var_te,
       tau_eff = tau_eff, truncation_source = src)
}

#' Raw moments `E[Y^j]`, `j = 1..4`, of a GPD truncated to `[0, T]`.
#'
#' `Y = (sigma/k)(tau - 1)`, so
#' `E[Y^j] = (sigma/k)^j sum_i C(j,i) (-1)^(j-i) E[tau^i]`.  At the
#' exponential limit `Y ~ Exp(sigma)` truncated to `[0, T]` and
#' `E[Y^j | Y <= T] = sigma^j j! pgamma(T/sigma, j+1) / (1 - exp(-T/sigma))`.
#' `Y` is the excess over the threshold; the caller adds `u_thr` back.
#' @noRd
trunc_gpd_raw_moments <- function(k, sigma, t_physical, S) {
  na_ret <- list(mu = NA_real_, m2 = NA_real_, m3 = NA_real_, m4 = NA_real_,
                 tau_eff = NA_real_, truncation_source = NA_character_)
  if (!is.finite(k) || !is.finite(sigma) || !is.finite(S) ||
        sigma <= 0 || S <= 1)
    return(na_ret)
  no_phys <- !is.finite(t_physical) || t_physical <= 0
  if (abs(k) < 1e-3) {
    if (no_phys) {
      return(list(mu = sigma, m2 = 2 * sigma^2, m3 = 6 * sigma^3,
                  m4 = 24 * sigma^4, tau_eff = NA_real_,
                  truncation_source = "S^k (no physical bound)"))
    }
    a <- t_physical / sigma
    denom_exp <- 1 - exp(-a)
    if (!is.finite(denom_exp) || denom_exp <= 0)
      return(c(na_ret, list(truncation_source = "exponential_limit (degenerate)")))
    e_y_j <- function(j) {
      sigma^j * gamma(j + 1) * stats::pgamma(a, j + 1, lower.tail = TRUE) / denom_exp
    }
    return(list(mu = e_y_j(1), m2 = e_y_j(2), m3 = e_y_j(3), m4 = e_y_j(4),
                tau_eff = NA_real_, truncation_source = "exponential_limit"))
  }
  tau_sk <- S^k
  if (no_phys) {
    tau_phys <- Inf
    src_base <- "S^k (no physical bound)"
  } else {
    tau_phys <- 1 + k * t_physical / sigma
    src_base <- NA_character_
  }
  if (!is.finite(tau_phys) || tau_phys <= 1) {
    tau_eff <- tau_sk
    src <- if (no_phys) src_base else "S^k (tau_phys not usable)"
  } else if (tau_phys <= tau_sk) {
    tau_eff <- tau_phys
    src <- "physical (y_max informative)"
  } else {
    tau_eff <- tau_sk
    src <- "S^k (y_max too loose)"
  }
  e_tau <- trunc_pareto_raw_moments(k, tau_eff, m_max = 4L)
  if (any(!is.finite(e_tau)))
    return(list(mu = NA_real_, m2 = NA_real_, m3 = NA_real_, m4 = NA_real_,
                tau_eff = tau_eff, truncation_source = src))
  s_over_k <- sigma / k
  e_tau_full <- c(1, e_tau)
  e_y <- numeric(4)
  for (j in 1:4) {
    coef <- vapply(0:j,
                   function(i) choose(j, i) * (-1)^(j - i) * e_tau_full[i + 1],
                   numeric(1))
    e_y[j] <- s_over_k^j * sum(coef)
  }
  list(mu = e_y[1], m2 = e_y[2], m3 = e_y[3], m4 = e_y[4],
       tau_eff = tau_eff, truncation_source = src)
}

#' Higher-order Jensen bias from raw moments.
#'
#' `bias_higher = -tau^2/2 + mu3 / (3 S^2 mu^3) - 3 tau^4 / 4`, with
#' `tau^2 = var / (S mu^2)`.  The three named components sum to
#' `bias_higher`.  Emitted but not used by the audit; it diverges at
#' extreme k.
#' @noRd
higher_order_jensen <- function(m1, m2, m3, m4, S) {
  na_ret <- list(bias_higher = NA_real_, leading = NA_real_, skew = NA_real_,
                 kurt = NA_real_, var_X = NA_real_, mu3_X = NA_real_)
  if (!is.finite(m1) || !is.finite(m2) || !is.finite(m3) ||
        !is.finite(m4) || !is.finite(S) || m1 <= 0 || S <= 1)
    return(na_ret)
  var_x <- m2 - m1^2
  mu3_x <- m3 - 3 * m1 * m2 + 2 * m1^3
  if (!is.finite(var_x) || var_x <= 0) return(na_ret)
  tau2 <- var_x / (S * m1^2)
  if (!is.finite(tau2) || tau2 <= 0) return(na_ret)
  leading <- -tau2 / 2
  skew <- mu3_x / (3 * S^2 * m1^3)
  kurt <- -3 * tau2^2 / 4
  list(bias_higher = leading + skew + kurt, leading = leading,
       skew = skew, kurt = kurt, var_X = var_x, mu3_X = mu3_x)
}

# ── Pareto-corrected (truncGPD) MCSE ─────────────────────────────────

#' Pareto-corrected (truncGPD) MCSE and Jensen bias of `log(mean(exp(x)))`
#'
#' The estimand is `elpd_i = log(mean_s exp(log_lik_s))`.  The heavy tail
#' of the summand `X = exp(log_lik - max(log_lik))` is fitted with a GPD
#' on the top-M exceedances, truncated at `tau_eff = min(tau_phys, S^k)`,
#' and combined with the empirical bulk into
#' `mcse_log = sqrt(v_total / S) / mu_total`.  The leading-order Jensen
#' bias is `-mcse_log^2 / 2`.
#'
#' Two invariants:
#'
#' * The GPD fit must run on the raw summand.  Do not pass a
#'   Pareto-smoothed sample.
#' * `y_max` is the physical upper bound of `exp(log_lik)`, which is
#'   family-specific (1 for the bounded discrete families,
#'   `dpois(y_i, y_i)` for poisson and negbinomial, `Inf` or the
#'   `sigma_min` soft bound for gaussian and student).  When the caller
#'   also has the leverage-aware hybrid bound
#'   `min(y_max, max_s exp(log_lik_s^full))`, it passes it as
#'   `y_max_alt` and gets a parallel `_hybrid` set from the same GPD fit.
#'
#' @param log_lik numeric S-vector of raw per-draw log-likelihood values.
#'   Fewer than 50 finite values give an all-NA result.
#' @param y_max physical upper bound on `exp(log_lik)`; `Inf` for
#'   unbounded support.
#' @param y_max_alt optional second bound (the hybrid); `NULL` or
#'   non-finite leaves every `_hybrid` field `NA`.
#' @return list of 17 fields.  The estimator module adds its own `_<id>`
#'   suffix to each name (`mcse_truncgpd_brute` and so on).  Fields: `mcse_truncgpd`,
#'   `bias_jensen_truncgpd`, `truncation_source`, `k_truncgpd`,
#'   `sigma_truncgpd`, `threshold_u`, `tau_eff`, the four `_hybrid`
#'   counterparts, `bias_jensen_higher_truncgpd`(`_hybrid`) and
#'   `skew_corr_truncgpd` / `kurt_corr_truncgpd` (`_hybrid`).
#' @examples
#' set.seed(1)
#' truncgpd_mcse(rnorm(4000, -2, 1), y_max = 1)$mcse_truncgpd
#' @export
truncgpd_mcse <- function(log_lik, y_max = Inf, y_max_alt = NULL) {
  na_row <- list(
    mcse_truncgpd = NA_real_,
    bias_jensen_truncgpd = NA_real_,
    truncation_source = NA_character_,
    k_truncgpd = NA_real_,
    sigma_truncgpd = NA_real_,
    threshold_u = NA_real_,
    tau_eff = NA_real_,
    mcse_truncgpd_hybrid = NA_real_,
    bias_jensen_truncgpd_hybrid = NA_real_,
    truncation_source_hybrid = NA_character_,
    tau_eff_hybrid = NA_real_,
    bias_jensen_higher_truncgpd = NA_real_,
    bias_jensen_higher_truncgpd_hybrid = NA_real_,
    skew_corr_truncgpd = NA_real_,
    kurt_corr_truncgpd = NA_real_,
    skew_corr_truncgpd_hybrid = NA_real_,
    kurt_corr_truncgpd_hybrid = NA_real_)
  log_lik <- as.numeric(log_lik)
  if (length(log_lik) < 50L || any(!is.finite(log_lik))) return(na_row)
  x <- exp(log_lik - max(log_lik))              # numerical stability
  scale <- exp(max(log_lik))
  s_draws <- length(x)
  ## Fit the GPD to the top-M exceedances with loo's wip prior, for
  ## consistency with the internals of `posterior::pareto_khat`.
  m <- as.integer(min(floor(0.2 * s_draws), floor(3 * sqrt(s_draws))))
  m <- max(m, 5L)
  x_sorted <- sort(x)
  u_thr <- x_sorted[s_draws - m]
  exc <- x_sorted[(s_draws - m + 1):s_draws] - u_thr
  exc <- exc[exc > 0]
  if (length(exc) < 5L) return(na_row)
  fit <- tryCatch(loo::gpdfit(exc, wip = TRUE), error = function(e) NULL)
  if (is.null(fit) || !is.finite(fit$k) || !is.finite(fit$sigma))
    return(na_row)
  ## Both bounds share the GPD fit; only `t_physical` differs.  The S^k
  ## cap is applied per bound inside `trunc_gpd_mean_var()`.
  y_max_norm <- y_max / scale
  t_physical <- y_max_norm - u_thr
  x_bulk <- x_sorted[1:(s_draws - m)]
  mu_bulk <- mean(x_bulk)
  v_bulk <- stats::var(x_bulk)
  p_tail <- m / s_draws
  m1_bulk <- mu_bulk
  m2_bulk <- mean(x_bulk^2)
  m3_bulk <- mean(x_bulk^3)
  m4_bulk <- mean(x_bulk^4)
  combine_to_mcse <- function(mv) {
    if (!is.finite(mv$mu) || !is.finite(mv$var))
      return(list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE))
    mu_tail_x <- u_thr + mv$mu
    v_tail_x <- mv$var
    mu_total <- (1 - p_tail) * mu_bulk + p_tail * mu_tail_x
    between <- (1 - p_tail) * p_tail * (mu_bulk - mu_tail_x)^2
    v_total <- (1 - p_tail) * v_bulk + p_tail * v_tail_x + between
    if (!is.finite(v_total) || v_total <= 0 || mu_total <= 0)
      return(list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE))
    mcse_log <- sqrt(v_total / s_draws) / mu_total
    list(mcse_log = mcse_log, bias_pred = -mcse_log^2 / 2, ok = TRUE)
  }
  combine_to_higher_jensen <- function(mv_raw) {
    if (!is.finite(mv_raw$mu) || !is.finite(mv_raw$m2) ||
          !is.finite(mv_raw$m3) || !is.finite(mv_raw$m4))
      return(higher_order_jensen(NA, NA, NA, NA, s_draws))
    ## E[X_tail^j] = sum_i C(j,i) u_thr^(j-i) E[Y^i].
    e_y_full <- c(1, mv_raw$mu, mv_raw$m2, mv_raw$m3, mv_raw$m4)
    m_tail <- numeric(4)
    for (j in 1:4) {
      coef <- vapply(0:j,
                     function(i) choose(j, i) * u_thr^(j - i) * e_y_full[i + 1],
                     numeric(1))
      m_tail[j] <- sum(coef)
    }
    m1_x <- (1 - p_tail) * m1_bulk + p_tail * m_tail[1]
    m2_x <- (1 - p_tail) * m2_bulk + p_tail * m_tail[2]
    m3_x <- (1 - p_tail) * m3_bulk + p_tail * m_tail[3]
    m4_x <- (1 - p_tail) * m4_bulk + p_tail * m_tail[4]
    higher_order_jensen(m1_x, m2_x, m3_x, m4_x, s_draws)
  }
  ## ---- Physical bound branch ----
  mv_phys <- trunc_gpd_mean_var(fit$k, fit$sigma, t_physical, S = s_draws)
  m_phys <- combine_to_mcse(mv_phys)
  mv_phys_raw <- trunc_gpd_raw_moments(fit$k, fit$sigma, t_physical, S = s_draws)
  h_phys <- combine_to_higher_jensen(mv_phys_raw)
  ## ---- Hybrid bound branch (optional, shares the GPD fit) ----
  use_alt <- !is.null(y_max_alt) && is.finite(y_max_alt) && y_max_alt > 0
  if (use_alt) {
    t_alt <- y_max_alt / scale - u_thr
    mv_alt <- trunc_gpd_mean_var(fit$k, fit$sigma, t_alt, S = s_draws)
    m_alt <- combine_to_mcse(mv_alt)
    mv_alt_raw <- trunc_gpd_raw_moments(fit$k, fit$sigma, t_alt, S = s_draws)
    h_alt <- combine_to_higher_jensen(mv_alt_raw)
  } else {
    mv_alt <- list(tau_eff = NA_real_, truncation_source = NA_character_)
    m_alt <- list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE)
    h_alt <- higher_order_jensen(NA, NA, NA, NA, s_draws)
  }
  list(
    mcse_truncgpd = m_phys$mcse_log,
    bias_jensen_truncgpd = m_phys$bias_pred,
    truncation_source = mv_phys$truncation_source,
    k_truncgpd = fit$k,
    sigma_truncgpd = fit$sigma,
    threshold_u = u_thr * scale,                 # de-stabilized
    tau_eff = mv_phys$tau_eff,
    mcse_truncgpd_hybrid = m_alt$mcse_log,
    bias_jensen_truncgpd_hybrid = m_alt$bias_pred,
    truncation_source_hybrid = mv_alt$truncation_source,
    tau_eff_hybrid = mv_alt$tau_eff,
    bias_jensen_higher_truncgpd = h_phys$bias_higher,
    bias_jensen_higher_truncgpd_hybrid = h_alt$bias_higher,
    skew_corr_truncgpd = h_phys$skew,
    kurt_corr_truncgpd = h_phys$kurt,
    skew_corr_truncgpd_hybrid = h_alt$skew,
    kurt_corr_truncgpd_hybrid = h_alt$kurt)
}

# ── Bounds of the brute-force summand ─────────────────────────────────
##
## With `y_max = Inf`, `tau_eff` is always the `S^k` cap. The brute-force
## predictors use the hybrid bound instead: the smallest of the
## physical/soft bound, the full-data bound and the finite-sample bound
## `S^k`.

## Family-aware upper bound on `exp(log_lik)` of ONE held-out
## observation. `Inf` for a NULL family, a non-finite `y_i` and an
## unknown family; otherwise:
##
##   bernoulli, binomial, beta_binomial, cumulative   1
##   poisson, negbinomial                             dpois(y, y); 1 at y = 0
##   gaussian, student                                (sigma_min sqrt(2 pi))^-n_g
##
## `sigma_min` is a low quantile (the callers use the 5 %) of the
## observation's residual-SD draws of the FOLD refit; NULL or non-finite
## gives `Inf`. The Student-t case uses the gaussian bound because
## `dt(0, nu) <= 1 / sqrt(2 pi)` for every `nu > 0`. A LOGO caller passes
## `n_g = 1` per observation and multiplies.
#' @noRd
brute_y_max <- function(family_name, y_i, sigma_min = NULL, n_g = 1L) {
  if (is.null(family_name) || !is.finite(y_i)) return(Inf)
  gaussian_soft <- function() {
    if (is.null(sigma_min) || !is.finite(sigma_min) || sigma_min <= 0)
      return(Inf)
    n_g <- as.integer(n_g)
    if (!is.finite(n_g) || n_g < 1L) n_g <- 1L
    (sigma_min * sqrt(2 * pi))^(-n_g)
  }
  switch(family_name,
         poisson       = if (y_i == 0) 1 else stats::dpois(y_i, lambda = y_i),
         negbinomial   = if (y_i == 0) 1 else stats::dpois(y_i, lambda = y_i),
         bernoulli     = 1,
         beta_binomial = 1,
         binomial      = 1,
         cumulative    = 1,
         gaussian      = gaussian_soft(),
         student       = gaussian_soft(),
         Inf)
}

## The bound of a cell with the field `y_max = function(y)`: the product
## of `y_max(y_i)` over the held-out observations. NULL when the cell has
## no such field (the family table of `brute_y_max()` then applies).
## `y_max(y_i)` is the largest value of p(y_i | theta) over theta.
#' @noRd
.lb_cell_y_max <- function(spec, y, obs) {
  f <- spec$y_max
  if (!is.function(f)) return(NULL)
  b <- vapply(as.integer(obs), function(i) as.numeric(f(y[i]))[1L], numeric(1))
  if (any(!is.finite(b) | b <= 0)) return(Inf)
  prod(b)
}

## The hybrid bound: `min(y_max, y_max_full)` when the full-data bound is
## finite and positive, else NA. `y_max_full` is `max_s exp(log_lik_full[s, i])`
## at the full-data draws (LOGO: the joint group density). NA leaves every
## `_hybrid` output of [truncgpd_mcse()] NA.
#' @noRd
.lb_hybrid_bound <- function(y_max, y_max_full) {
  y_max_full <- suppressWarnings(as.numeric(y_max_full))
  if (length(y_max_full) == 1L && is.finite(y_max_full) && y_max_full > 0)
    min(as.numeric(y_max), y_max_full)
  else NA_real_
}

# ── PSIS truncGPD Jensen bias predictor ───────────────────────────────

## The per-fold `bias_jensen_truncgpd_psis` of one fold's log-likelihood
## vector.
## Used for `psis` and `psis_int_*`:
##
## * the truncGPD pair of [truncgpd_mcse()] on the raw log ratios
##   `-log_lik`, with `y_max = Inf` and no hybrid bound;
## * its own per-fold `r_eff = ESS_mean(exp(ll - max ll)) / S`,
##   chain-reshaped when `S` divides by `n_chains`, clamped to
##   `[1e-3, 1]`, and 1 when the ESS fails. It is not the `r_eff` of
##   [psis_elpd_fold()], which is 1 by convention;
## * the sign flip: `elpd_loo = -log mean(r)`, so the Jensen bias of the
##   PSIS estimate is `+mcse^2 / 2`, scaled by `1 / r_eff`.
##
## A non-finite log-likelihood gives NA.
#' @noRd
psis_truncgpd_bias <- function(log_lik, n_chains = 1L) {
  ll <- as.numeric(log_lik)
  if (!length(ll) || any(!is.finite(ll))) return(NA_real_)
  s_draws <- length(ll)
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (!length(n_ch) || is.na(n_ch) || n_ch < 1L) n_ch <- 1L
  lik <- exp(ll - max(ll))
  ess <- .lb_es_ess_chains(lik, n_ch)
  r_eff <- if (is.finite(ess) && ess > 0) ess / s_draws else 1.0
  r_eff <- max(min(r_eff, 1.0), 1e-3)
  d <- tryCatch(truncgpd_mcse(-ll, y_max = Inf), error = function(e) NULL)
  if (is.null(d)) return(NA_real_)
  b <- as.numeric(d$bias_jensen_truncgpd)
  if (is.finite(b)) b <- b / r_eff
  -b
}

# ── MixIS Jensen bias predictor ───────────────────────────────────────

## The two terms of the MixIS Jensen bias predictor, for one mixture fit:
##
## * `plug_in[i]`: the per-fold term of the weights `v[, i]`,
##   `mc^2 / 2` with `mc = sd(v_i) / (sqrt(ESS(v_i)) mean(v_i))`.
##   Non-finite draws are dropped
##   per column, fewer than 2 finite draws give NA, a constant column
##   gives 0, and a failed ESS falls back to the draw count.
## * `common`: the term of the shared `log mean u`, `-mcse_u^2 / 2` with
##   `u = exp(-l_common)` (shifted; the ratio is scale-invariant). It is
##   a per-fold contribution, repeated on every fold, so the cell total
##   contains `n_folds * common`.
##
## `bias` is `plug_in + common` per fold, and its fold sum is the
## cell-total bias predictor of every MixIS variant (`mixis`,
## `mixis_bal`, `mixis_int*`). `v` and `l_common` contain the method's
## `log alpha`, so one function serves the balanced variants.
#' @noRd
mixis_jensen_bias <- function(v, l_common, n_chains = 1L) {
  v <- as.matrix(v)
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (!length(n_ch) || is.na(n_ch) || n_ch < 1L) n_ch <- 1L
  ess_of <- function(x) .lb_es_ess_chains(x, n_ch)
  plug_in <- vapply(seq_len(ncol(v)), function(i) {
    w <- v[, i]
    w <- w[is.finite(w)]
    n <- length(w)
    if (n < 2L) return(NA_real_)
    mu <- mean(w)
    sdw <- stats::sd(w)
    if (!is.finite(mu) || mu <= 0 || !is.finite(sdw) || sdw == 0) return(0)
    ess <- ess_of(w)
    if (!is.finite(ess) || ess <= 0) ess <- n
    mc <- sdw / (sqrt(ess) * mu)
    mc^2 / 2
  }, numeric(1))
  common <- local({
    lc <- as.numeric(l_common)
    if (!length(lc) || any(!is.finite(lc))) return(NA_real_)
    nl <- -lc
    u <- exp(nl - max(nl))
    mu <- mean(u)
    sdu <- stats::sd(u)
    if (!is.finite(mu) || mu <= 0 || !is.finite(sdu)) return(NA_real_)
    ess <- ess_of(u)
    if (!is.finite(ess) || ess <= 0) return(NA_real_)
    mcse_u <- sdu / (sqrt(ess) * mu)
    -mcse_u^2 / 2
  })
  list(plug_in = plug_in, common = common, bias = plug_in + common)
}

# ── Post-MM diagnostics of moment matching ───────────────────────────

#' k_F fallback: substitute the truncGPD estimate where the raw k is NA.
#'
#' `posterior::pareto_khat` on the concentrated post-MM summand
#' `a = w * lik` returns NA on a large share of MM-fired folds (lsat 83 %,
#' sleep 33 %, roaches 22 %).  The truncGPD estimate gives a value for
#' almost all of them and agrees where both compute (cor 0.79, 97.4 %
#' agreement on the `<= 0.7` threshold).
#' @noRd
coalesce_k_f <- function(k_raw, k_truncgpd) {
  a <- as.numeric(k_raw)
  b <- rep_len(as.numeric(k_truncgpd), length(a))
  ifelse(is.na(a), b, a)
}

#' Post-MM diagnostics `k_w` and `k_F` of moment matching for one fold
#'
#' `k_w` is the Pareto-k of the importance weights themselves.  `k_F` is
#' the functional Pareto-k of the elpd-relevant integrand
#' `a_s = w_s * p(y_i | theta_s)`.  The recipe for `k_F`:
#' `a = exp(log_w + log_lik - max(log_w + log_lik))`, then
#' `pareto_khat(a, r_eff = 1, tail = "right")` on the raw product, with
#' the NA fallback of `coalesce_k_f()`.  `k_F_iter0` is the same
#' quantity at the pre-MM weights.
#'
#' Use `k_w < 0.7` plus the r_eff-corrected MCSE as the per-rep trust
#' diagnostic.  Do not apply a threshold to `k_F`: the per-draw `lik` is
#' bounded or soft-bounded, so `k_w` sets the variance, and the MCSE is
#' calibrated across every `k_F` bin.  `k_max = max(k_w, k_F)` is the
#' audit `%flag` composite only.
#'
#' @param lw_before numeric S-vector of log weights before moment
#'   matching (the PSIS-smoothed log weights of the fold).  `NULL` leaves
#'   `k_F_iter0` at `NA`.
#' @param lw_after numeric S-vector of log weights after moment matching,
#'   normalized or not; the Pareto-k is scale-invariant.
#' @param log_lik numeric S-vector of `log p(y_i | theta_s)` at the same
#'   draws as `lw_after`.
#' @param k_truncgpd optional truncGPD Pareto-k of the same post-MM
#'   summand, used only where the raw `k_F` is `NA`.
#' @param n_chains integer chain count, for the autocorrelation-corrected
#'   ESS of the summand.
#' @return list with `k_w`, `k_F`, `k_F_iter0` and `ess`.
#' @examples
#' set.seed(1)
#' S <- 4000
#' lw <- rnorm(S)
#' mm_gate_diagnostics(lw, lw - 0.5, rnorm(S))$k_w
#' @export
mm_gate_diagnostics <- function(lw_before, lw_after, log_lik,
                                k_truncgpd = NULL, n_chains = 1L) {
  out <- list(k_w = NA_real_, k_F = NA_real_, k_F_iter0 = NA_real_,
              ess = NA_real_)
  log_lik <- as.numeric(log_lik)
  lw_after <- as.numeric(lw_after)
  if (!length(lw_after) || any(!is.finite(lw_after))) return(out)
  ## k_w: the weights side, on the canonical convention.
  out$k_w <- pareto_k(lw_after, r_eff = 1, tail = "right",
                      are_log_weights = TRUE)
  if (length(log_lik) != length(lw_after) || any(!is.finite(log_lik)))
    return(out)
  ## k_F: the functional side, on the raw product w * lik.
  functional_k <- function(lw) {
    a <- exp(lw + log_lik - max(lw + log_lik))
    if (any(!is.finite(a)) || all(a == 0)) return(NA_real_)
    pareto_k(a, r_eff = 1, tail = "right")
  }
  out$k_F <- functional_k(lw_after)
  if (!is.null(k_truncgpd))
    out$k_F <- coalesce_k_f(out$k_F, k_truncgpd)
  if (!is.null(lw_before)) {
    lw_before <- as.numeric(lw_before)
    if (length(lw_before) == length(log_lik) && all(is.finite(lw_before)))
      out$k_F_iter0 <- functional_k(lw_before)
  }
  a <- exp(lw_after + log_lik - max(lw_after + log_lik))
  out$ess <- .lb_es_ess_chains(a, n_chains)
  out
}

# ── Cell-total IJ MCSE ───────────────────────────────────────────────

#' `ess_basic(x) / length(x)` on a chain-major series
#'
#' The `r_eff` of an influence series, on the chain-major layout
#' (chain 1's draws first).  `NA_real_` when the chain count does not
#' divide the length, and `NA_real_` when the ESS fails or is not
#' positive, so a caller can fall back to the uncorrected sum of
#' squares.
#'
#' [ij_total_mcse()] and the per-fold bridge terms
#' (`.lb_ij_fold_terms()`, `R/est_bridge.R`) both use this definition.
#'
#' @param x numeric influence series, chain-major.
#' @param n_chains integer chain count.
#' @return `ESS(x) / length(x)`, or `NA_real_`.
#' @noRd
.lb_ij_reff <- function(x, n_chains) {
  s_draws <- length(x)
  n_ch <- as.integer(n_chains)
  if (is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L) return(NA_real_)
  len <- s_draws %/% n_ch
  e <- tryCatch(posterior::ess_basic(
    posterior::as_draws_array(array(matrix(x, ncol = n_ch),
                                    dim = c(len, n_ch, 1)))),
    error = function(e) NA_real_)
  if (is.finite(e) && e > 0) e / s_draws else NA_real_
}

#' Covariance-aware cell-total MCSE of a PSIS-family estimator
#'
#' The infinitesimal-jackknife (influence-function) cell total.
#'
#' With normalized PSIS weights `w_{i,s}` and `elpd_i = log(sum_s w_{i,s}
#' exp(ll_{i,s}))`, the influence of draw `s` on fold `i` is
#' `L_{i,s} = w_{i,s} (exp(ll_{i,s} - elpd_i) - 1)`, which sums to 0 over
#' `s`.  The per-fold MCSE is `sqrt(sum_s L_{i,s}^2)`.  For the cell total
#' the influences add per draw before squaring, `psi_s = sum_i L_{i,s}`,
#' which keeps the cross-fold covariance that the per-fold RSS drops:
#' `mcse_ij = sqrt(sum_s psi_s^2 / r_eff_psi)`, with
#' `r_eff_psi = ess_basic(psi) / S`.
#'
#' The whole PSIS family shares one full fit, so the per-fold errors
#' are positively correlated and the RSS understates the realized
#' cross-rep SD by 1.4 to 2 times (median `mcse/sd` 0.65 against 0.93 for
#' the IJ).  This is a variance estimator only.  The Jensen bias
#' predictor is additive over folds and must keep the RSS form.
#'
#' @param log_lik S by N matrix of pointwise log-likelihood draws.
#' @param psis_loo the `loo` object of the same cell, built with
#'   `save_psis = TRUE`.
#' @param n_chains integer chain count, for the `r_eff` correction of
#'   `psi`.
#' @return the scalar cell-total MCSE; the uncorrected IJ when the ESS is
#'   unavailable, and `NA_real_` on any failure.  It never raises.
#' @examples
#' set.seed(1)
#' ll <- matrix(rnorm(2000 * 4), 2000, 4)
#' ij_total_mcse(ll, suppressWarnings(loo::loo(ll, r_eff = 1, save_psis = TRUE)))
#' @export
ij_total_mcse <- function(log_lik, psis_loo, n_chains = 1L) {
  tryCatch({
    if (is.null(psis_loo$psis_object)) return(NA_real_)
    ll <- as.matrix(log_lik)
    elpd_i <- as.numeric(psis_loo$pointwise[, "elpd_loo"])
    lw <- psis_loo$psis_object$log_weights
    lse <- apply(lw, 2, function(co) {
      m <- max(co)
      m + log(sum(exp(co - m)))
    })
    w <- exp(sweep(lw, 2, lse, "-"))
    lm_mat <- w * (exp(sweep(ll, 2, elpd_i, "-")) - 1)
    psi <- rowSums(lm_mat)
    rpsi <- .lb_ij_reff(psi, n_chains)
    v <- sum(psi^2, na.rm = TRUE)
    if (is.finite(rpsi) && rpsi > 0) sqrt(v / rpsi) else sqrt(v)
  }, error = function(e) NA_real_)
}

# ── Cell-total MCSE of mixture importance sampling ───────────────────

#' Joint cell-total MCSE of a mixture-IS (`mixis`) estimate
#'
#' The cell total is
#' `elpd_total = sum_i elpd_i = N log(mean u) - sum_i log(mean v_i)`,
#' with `u_s = 1 / m_s` and `v_{s,i}` the fold's mixture weights.  Its
#' per-draw influence function is
#'
#' `phi_total[s] = N (u_s - mean u) / mean u - sum_i (v_{s,i} - mean v_i) / mean v_i`
#'
#' and `Var(elpd_total) ~ var(phi_total) / ESS(phi_total)`.
#'
#' This is not `sqrt(sum_i mcse_elpd_i^2)`.  The per-fold MCSEs are
#' correlated through the common term `u`, whose contribution is
#' amplified `N`-fold in `phi_total`, while the per-fold `v`
#' contributions cancel across `i`.  The RSS understates the realized
#' cross-rep SD by up to 3 times (roaches_p 3.4 against 9.7 nat).  The
#' audit reads this scalar with `mcse_cell_total = TRUE`.
#'
#' `u` is computed as `exp(-(l_common - min(l_common)))`.  The unshifted
#' `exp(-l_common)` underflows to 0 once `l_common > 745`, which is the
#' roaches regime (`l_common` in 732..1150), and then gives `NA` on the
#' cell that needs the value most.  `u` enters only through
#' `(u - mean u) / mean u`, so the shift does not change the value
#' (`.lb_mixis_mcse()` in `R/est_mixis.R` uses the same method; checked
#' in `test-est-mixis.R` and `test-diagnostics.R`).
#'
#' @param l_common Numeric vector of length `S`; the mixture common term
#'   `log m_s` (`.lb_mixis_terms()$l_common`).
#' @param mixis_w `S` by `N` matrix of mixture weights, `exp(log_w)`.
#' @param n_chains Integer chain count of the mixture fit, for the
#'   autocorrelation-corrected ESS.  It must divide `S`.
#' @return The scalar cell-total MCSE, or `NA_real_` when the means are
#'   degenerate or the ESS is unavailable.
#' @examples
#' set.seed(1)
#' ll <- matrix(stats::rnorm(400 * 4, -1.2, 0.6), 400, 4)
#' l_common <- matrixStats::rowLogSumExps(-ll)
#' mixis_total_mcse(l_common, exp(-ll - l_common), n_chains = 4L)
#' @export
mixis_total_mcse <- function(l_common, mixis_w, n_chains = 1L) {
  if (!is.matrix(mixis_w))
    stop("mixis_total_mcse(): `mixis_w` must be a matrix (S x N)")
  s_draws <- nrow(mixis_w)
  n <- ncol(mixis_w)
  l_common <- as.numeric(l_common)
  if (length(l_common) != s_draws)
    stop(sprintf(paste0("mixis_total_mcse(): length(l_common) = %d, ",
                        "nrow(mixis_w) = %d"), length(l_common), s_draws))
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (length(n_ch) != 1L || is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L)
    stop(sprintf("mixis_total_mcse(): nrow(mixis_w) = %d is not divisible by n_chains = %s",
                 s_draws, paste(format(n_chains), collapse = " ")))
  ## Shift by `min(l_common)` before `exp()` to avoid the underflow; the
  ## shift does not change the value (see the description above).
  u <- exp(-(l_common - min(l_common)))
  mean_u <- mean(u)
  mean_v <- colMeans(mixis_w)
  if (!is.finite(mean_u) || mean_u <= 0 ||
        any(!is.finite(mean_v)) || any(mean_v <= 0))
    return(NA_real_)
  infl_u <- (u - mean_u) / mean_u
  infl_v <- sweep(mixis_w, 2L, mean_v, "/") - 1
  ## phi_total[s] = N * infl_u[s] - sum_i infl_v[s, i]
  phi_total <- n * infl_u - rowSums(infl_v)
  var_phi <- stats::var(phi_total)
  ess_phi <- .lb_es_ess_chains(phi_total, n_ch)
  if (!length(ess_phi) || !is.finite(ess_phi) || ess_phi <= 0)
    ess_phi <- NA_real_
  if (is.finite(var_phi) && is.finite(ess_phi)) sqrt(var_phi / ess_phi)
  else NA_real_
}
