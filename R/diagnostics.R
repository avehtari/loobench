## diagnostics.R --- importance-sampling diagnostics and MCSE.
##
## This file holds every diagnostic and every MCSE of the package. An
## estimator module must not define one of its own. This includes
## `.lb_infl_mcse()` (the delta-form MCSE of a self-normalized
## log-mean-exp, with the `r_eff` of its influence series; the default
## per-fold MCSE of PSIS, post-MM PSIS, `brute` and `.lb_mcse_iwmm()`),
## `.lb_mcse_log_mean_exp()` (the log-mean-exp MCSE with uniform
## weights, used by `brute`), `.lb_dup_mcse_weighted_lme()` (the loo
## Eq. 6 log-normal form, which gives the `_lognormal` variant columns),
## `.lb_ij_reff()` (the by-chain `ess_basic` relative
## efficiency of an influence series, which [ij_total_mcse()],
## `.lb_infl_mcse()` and the per-fold bridge IJ terms share),
## `.lb_split_infl_var()` (the variance of a split moment-matched
## estimate, by halves, with `.lb_ij_reff()` per half) and
## `.lb_es_ess_chains()` (the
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
##   * The per-fold MCSE of a self-normalized log-mean-exp
##     `log sum_s w_s g_s` is the delta form `sqrt(c2 / r_eff)`.  `c2` is
##     the sum of squares of the influence series
##     `L_s = w_s (g_s / p_hat - 1)`, and `r_eff` is the relative
##     by-chain ESS of `L`, clipped to `[1e-3, 1]`.  For PSIS this equals
##     the per-fold
##     term of [ij_total_mcse()] when that ratio is at most 1 and the
##     chain count divides `S`.  The log-normal form
##     `sqrt(log(1 + c2 / r_eff))` and loo's `r_eff` of the likelihood
##     stay as variant columns (`mcse_<id>_loopkg`, `mcse_<id>_lognormal`).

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

## The tail length `M` of the GPD fits: `min(floor(0.2 S), floor(3
## sqrt(S)))`, at least 5. It is the tail length of
## `posterior::pareto_khat` at `r_eff = 1`.
#' @noRd
.lb_tail_length <- function(s) {
  max(as.integer(min(floor(0.2 * s), floor(3 * sqrt(s)))), 5L)
}

## `exp(l - l_max) - exp(l_u - l_max)` from log values, with a relative
## error of a few ulp. The plain difference loses all digits when
## `exp(l)` and `exp(l_u)` round to the same double: a held-out
## likelihood near its bound 1 (log-likelihood above about -1e-16) gives
## ties at 1 in `exp(ll - max(ll))`. `expm1` gives the difference for
## `l - l_u < 1`. For `l - l_u >= 1`, the plain difference loses less
## than one bit. A non-finite `l`, and `exp(l_u - l_max) = 0`, give the plain
## difference.
#' @noRd
.lb_exceed_log <- function(l, l_u, l_max) {
  a <- exp(l_u - l_max)
  d <- l - l_u
  out <- exp(l - l_max) - a
  near <- is.finite(d) & d < 1 & a > 0
  out[near] <- a * expm1(d[near])
  out
}

## The distance `p / exp(l_max) - exp(l_u - l_max)` from the threshold to
## a bound `p` of `exp(log_lik)`, from log values where `p > 0`
## ([.lb_exceed_log()]). `p = Inf` gives `Inf`. Near 1, a bound that
## comes from `exp()` of a log value (the full-data bound) is rounded to
## 1 in double precision; the distance is then the distance to 1.
#' @noRd
.lb_bound_dist <- function(p, l_u, l_max) {
  if (is.finite(p) && p > 0) .lb_exceed_log(log(p), l_u, l_max)
  else p / exp(l_max) - exp(l_u - l_max)
}

## TRUE when a finite positive bound `p` of `exp(log_lik)` is below the
## largest draw `exp(l_max)` by more than rounding: the log gap is above
## `1e-12 max(1, |l_max|)`.
#' @noRd
.lb_bound_below_draw <- function(p, l_max) {
  p <- suppressWarnings(as.numeric(p))
  length(p) == 1L && is.finite(p) && p > 0 && length(l_max) == 1L &&
    is.finite(l_max) && log(p) < l_max - 1e-12 * max(1, abs(l_max))
}

## The Pareto-k of the right tail of `exp(ll)`. The fit runs on
## `exp(ll - max(ll))` minus its value at the tail threshold, computed
## from the log values ([.lb_exceed_log()]). The GPD fit uses only the
## exceedances over the threshold, so the shift does not change k. Near
## the bound 1, the shifted values stay distinct where `exp(ll -
## max(ll))` has ties.
#' @noRd
.lb_pareto_k_lik <- function(ll) {
  ll <- as.numeric(ll)
  s <- length(ll)
  if (!s || any(!is.finite(ll))) return(NA_real_)
  m <- .lb_tail_length(s)
  if (s <= m) return(pareto_k(exp(ll - max(ll))))
  l_u <- sort(ll, partial = s - m)[s - m]
  pareto_k(.lb_exceed_log(ll, l_u, max(ll)))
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
#' the MCSE too large.  Used only for the loo comparison variant of the
#' PSIS MCSE (`mcse_loopkg` of [psis_elpd_fold()]), never for the PSIS tail
#' length.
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

# ── Per-fold MCSE of a self-normalized log-mean-exp ──────────────────

#' Clip a per-fold relative efficiency to `[1e-3, 1]`
#'
#' A value that is `NA`, not finite or not positive gives 1.
#'
#' @param r numeric scalar.
#' @return numeric scalar in `[1e-3, 1]`.
#' @noRd
.lb_clip_reff <- function(r) {
  r <- suppressWarnings(as.numeric(r))
  if (length(r) != 1L || !is.finite(r) || r <= 0) return(1.0)
  max(min(r, 1.0), 1e-3)
}

#' Delta-form MCSE of `log(sum_s w_s exp(log_g_s))` with the influence r_eff
#'
#' With normalized weights `w` and `g = exp(log_g - max(log_g))`, the
#' estimate is `p_hat = sum_s w_s g_s`.  The influence of draw `s` on
#' `log p_hat` is `L_s = w_s (g_s / p_hat - 1)`, and
#' `c2 = sum_s L_s^2` is the relative variance of `p_hat` at
#' `r_eff = 1`.  The MCSE of `log p_hat` is the delta form
#' `sqrt(c2 / r_eff)`.
#'
#' `r_eff` is `ess_basic(L) / S` from [.lb_ij_reff()], with `L` as an
#' iterations x chains matrix, clipped to `[1e-3, 1]` by
#' [.lb_clip_reff()].  A chain count that is not valid or does not
#' divide `S` gives one chain.  An ESS that is `NA` gives `r_eff = 1`.
#' For uniform weights `L` is a linear function of `g`, so `r_eff` is the
#' relative ESS of `g`.
#'
#' For PSIS weights the MCSE equals the per-fold term of
#' [ij_total_mcse()] only when the ESS ratio is at most 1 (no clip) and
#' the chain count divides `S`.  Otherwise the two use different
#' `r_eff`: [ij_total_mcse()] does not clip, and it uses `r_eff = 1`
#' when the chain count does not divide `S`.
#'
#' The rescaling by `max(log_g)` does not change `L`.  A weight of 0 (a
#' log weight of `-Inf`) is permitted; such a draw has `L_s = 0`.
#'
#' @param log_g numeric vector of log values, chain-major.
#' @param w `NULL` for uniform weights `1/S`, else a weight vector of the
#'   same length as `log_g`.  The function normalizes it.
#' @param n_chains integer chain count, for the `r_eff` of `L`.
#' @param log_w optional log weights; used when `w` is `NULL`.  The
#'   function normalizes them with a max-shift.
#' @param split `TRUE` when the draws come from a split moment-matching
#'   step (two halves from two proposals).  Then the variance is that of
#'   [.lb_split_infl_var()], `mcse` is its square root, and `r_eff` is
#'   `c2 / variance` clipped to `[1e-3, 1]`.  The clip at 1 makes `r_eff`
#'   conservative for a caller that needs one relESS.  An odd `S` splits
#'   at `floor(S/2)`.  A degenerate variance or `S < 4` gives the form
#'   without `split`.
#' @param keep_infl `TRUE` adds the influence series `L` as the element
#'   `infl` (`NULL` on a degenerate input).  The cell-total IJ MCSE of
#'   `psis_mm` and `psis_mm_int_<m>` sums these series over the folds.
#' @return list with `mcse`, `r_eff` and `c2`; all `NA_real_` on a
#'   degenerate input (an empty or non-finite `log_g` where the weight is
#'   positive, a weight sum that is not positive, `p_hat = 0`).
#' @noRd
.lb_infl_mcse <- function(log_g, w = NULL, n_chains = 1L, log_w = NULL,
                          split = FALSE, keep_infl = FALSE) {
  na <- list(mcse = NA_real_, r_eff = NA_real_, c2 = NA_real_)
  log_g <- as.numeric(log_g)
  s_draws <- length(log_g)
  if (!s_draws) return(na)
  if (is.null(w) && !is.null(log_w)) {
    log_w <- as.numeric(log_w)
    if (length(log_w) != s_draws || anyNA(log_w) || any(log_w == Inf))
      return(na)
    max_w <- max(log_w)
    if (!is.finite(max_w)) return(na)
    w <- exp(log_w - max_w)
  }
  if (is.null(w)) {
    w <- rep(1 / s_draws, s_draws)
  } else {
    w <- as.numeric(w)
    if (length(w) != s_draws || any(!is.finite(w)) || any(w < 0)) return(na)
    sum_w <- sum(w)
    if (!is.finite(sum_w) || sum_w <= 0) return(na)
    w <- w / sum_w
  }
  pos <- w > 0
  if (anyNA(log_g[pos]) || any(log_g[pos] == Inf)) return(na)
  max_g <- max(log_g[pos])
  if (!is.finite(max_g)) return(na)
  g <- numeric(s_draws)
  g[pos] <- exp(log_g[pos] - max_g)
  p_hat <- sum(w * g)
  if (!is.finite(p_hat) || p_hat <= 0) return(na)
  infl <- w * (g / p_hat - 1)
  c2 <- sum(infl^2)
  if (!is.finite(c2)) return(na)
  ## A chain count that is not valid or does not divide S gives one chain,
  ## as in `.lb_mcse_log_mean_exp()`.
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (length(n_ch) != 1L || is.na(n_ch) || n_ch < 1L ||
        s_draws %% n_ch != 0L)
    n_ch <- 1L
  out <- NULL
  if (isTRUE(split) && s_draws >= 4L) {
    v <- .lb_split_infl_var(infl, n_ch)
    if (is.finite(v) && v > 0)
      out <- list(mcse = sqrt(v), r_eff = .lb_clip_reff(c2 / v), c2 = c2)
  }
  if (is.null(out)) {
    r_eff <- .lb_clip_reff(.lb_ij_reff(infl, n_ch))
    out <- list(mcse = sqrt(c2 / r_eff), r_eff = r_eff, c2 = c2)
  }
  if (isTRUE(keep_infl)) out$infl <- infl
  out
}

#' Variance of a split moment-matched estimate, by halves
#'
#' With `split = TRUE`, moment matching gives draws in two halves: rows
#' `1..floor(S/2)` come from one proposal and the other rows from
#' another (loo:
#' transformed and original draws; iwmm: two transformations).  The
#' weights refer to the mixture of the two proposals, so the estimate is
#' a stratified estimate with two strata.  The difference between the
#' mean influences of the halves is not Monte Carlo variance.  A by-chain
#' ESS of the whole series counts it as between-chain variance and gives
#' a relESS near the lower clip.
#'
#' The variance is `sum_h sum_{s in h} (L_s - mean_h L)^2 / r_h`.  `r_h`
#' is the clipped [.lb_ij_reff()] of half `h`.  The first half is rows
#' `1..floor(S/2)`, as in loo and iwmm.  With an even `S` and an even
#' chain count, each half has `n_chains / 2` whole chains.  Otherwise the
#' half boundary is inside a chain, and each half counts as one chain.
#' The ESS of one chain does not use the chain boundaries inside the half.
#'
#' The subtraction of the half means also removes a real difference
#' between the chains of the two halves, for example when the chains of
#' the full fit do not mix.  The convergence diagnostics of the full fit
#' must find that case.
#'
#' @param infl numeric influence series, chain-major, length at least 4.
#' @param n_chains integer chain count that divides the length.
#' @return the variance, or `NA_real_` on a degenerate input.
#' @noRd
.lb_split_infl_var <- function(infl, n_chains) {
  s_half <- length(infl) %/% 2L
  n_h <- if (2L * s_half == length(infl) && n_chains %% 2L == 0L &&
               s_half %% (n_chains %/% 2L) == 0L)
    n_chains %/% 2L else 1L
  halves <- list(infl[seq_len(s_half)], infl[-seq_len(s_half)])
  v <- vapply(halves, function(x) {
    ss <- sum((x - mean(x))^2)
    if (ss == 0) return(0)
    ss / .lb_clip_reff(.lb_ij_reff(x, n_h))
  }, numeric(1))
  sum(v)
}

#' relESS of a brute-force truncGPD summand
#'
#' The relative efficiency that divides the draw count of the
#' brute-force truncGPD MCSE ([truncgpd_mcse()] with `r_eff`): the
#' `r_eff` of [.lb_infl_mcse()], that is the by-chain `ess_basic()` of
#' the influence series of the estimate divided by `S`, clipped to
#' `[1e-3, 1]`.  For a plain mean (`log_w = NULL`) the influence is
#' `(g - mean g) / (S mean g)`, so relESS is the relative ESS of the
#' likelihood values.  For a weighted estimate (the post-MM summand)
#' `log_w` holds the weights.  A chain count that does not divide `S`
#' gives one chain.  A degenerate input gives 1.
#'
#' @param log_g numeric S-vector of log values, chain-major.
#' @param n_chains integer chain count.
#' @param log_w optional log weights of the same length.
#' @param split `TRUE` for draws of a split moment-matching step; see
#'   [.lb_infl_mcse()].
#' @return one number in `[1e-3, 1]`.
#' @noRd
.lb_truncgpd_rel_ess <- function(log_g, n_chains = 1L, log_w = NULL,
                                 split = FALSE) {
  r <- tryCatch(.lb_infl_mcse(log_g, n_chains = n_chains, log_w = log_w,
                              split = split)$r_eff,
                error = function(e) NA_real_)
  .lb_clip_reff(r)
}

#' MCSE of `log(sum_s w_s exp(log_g_s))` by loo Eq. 6, log-normal form
#'
#' The log-normal variant of the log-mean-exp MCSE: the rescaling by
#' `max(log_g)`, the weighted expectation, the `r_eff` of `log_g`, the
#' weighted plug-in variance, and the log-normal moment match
#' `log(1 + var_epd / e_epd^2)`.  It gives the `mcse_<id>_lognormal`
#' columns; the default MCSE is [.lb_infl_mcse()].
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

#' MCSE of `log(mean(exp(x)))` with uniform weights
#'
#' The draws already come from the target (a fold posterior), so
#' `w_s = 1/S`.  Two forms:
#'
#' * `"delta"` (the default): [.lb_infl_mcse()] with uniform weights,
#'   `sqrt(c2 / r_eff)` with `c2 = var_epd / E_epd^2` at `r_eff = 1` and
#'   `r_eff = ess_basic(lik) / S` ([.lb_ij_reff()]), clipped to
#'   `[1e-3, 1]`.
#' * `"lognormal"`: loo Eq. 6, `var_epd = sum((lik - E_epd)^2) /
#'   (S^2 r_eff)` mapped to the log scale by the log-normal moment match
#'   `log(1 + var_epd / E_epd^2)`, with `r_eff = ess_mean(log_lik) / S`
#'   by chains and not clipped ([.lb_dup_mcse_weighted_lme()]).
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
#' @param form `"delta"` or `"lognormal"`.
#' @return the log-scale MCSE, or `NA_real_` on a degenerate input.
#' @noRd
.lb_mcse_log_mean_exp <- function(log_lik, n_chains = 1L,
                                  form = c("delta", "lognormal")) {
  form <- match.arg(form)
  log_lik <- as.numeric(log_lik)
  s_draws <- length(log_lik)
  if (!s_draws || any(!is.finite(log_lik))) return(NA_real_)
  n_ch <- as.integer(n_chains)
  if (is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L) n_ch <- 1L
  if (identical(form, "lognormal"))
    return(.lb_dup_mcse_weighted_lme(log_lik, w = NULL, n_chains = n_ch))
  .lb_infl_mcse(log_lik, w = NULL, n_chains = n_ch)$mcse
}

# ── PSIS-LOO per fold ────────────────────────────────────────────────

#' PSIS-LOO estimate, MCSE and Pareto-k for one fold
#'
#' Calls `loo::loo(ll, r_eff = 1, save_psis = TRUE)` and reads the
#' pointwise `elpd_loo`, the Pareto-k and the `r_eff = 1` MCSE plug-in
#' from it.  Then it computes the MCSE from the PSIS weights.
#'
#' The MCSE is the delta form of the influence series.  With the
#' normalized PSIS weights `w_s` and `elpd_i = log sum_s w_s
#' exp(ll_{s,i})`, the influence of draw `s` is
#' `L_s = w_s (exp(ll_{s,i} - elpd_i) - 1)`, and
#' `mcse = sqrt(sum_s L_s^2 / r_eff)` with `r_eff = ess_basic(L) / S`,
#' clipped to `[1e-3, 1]` (1 when the ESS is `NA`).  The ESS uses the
#' chains: `L` is an iterations x chains matrix (chain-major draws).  A
#' chain count that does not divide `S` gives one chain.  The MCSE equals
#' the per-fold term of [ij_total_mcse()] only when
#' `ess_basic(L) / S <= 1` and the chain count divides `S`.
#'
#' `mcse_loopkg` is the value of the loo package: the `r_eff = 1` plug-in
#' corrected with the per-obs `r_eff` of the likelihood,
#' `ESS_mean(exp(ll_i - max ll_i)) / S` by chains, clipped to
#' `[1e-3, 1]`.  It is a comparison variant.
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
#' @return list with `elpd`, `mcse` (the delta form with the influence
#'   `r_eff`), `k` (the PSIS Pareto-k, `k_psis`), `mcse_reff1` (loo's
#'   `r_eff = 1` plug-in), `mcse_loopkg` (the loo variant), `r_eff` (the
#'   influence `r_eff` of `mcse`) and `r_eff_lik` (the `r_eff` of
#'   `mcse_loopkg`).  Scalars for a vector input, vectors of length N for a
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
  r_eff_lik <- reff_per_obs(ll, n_chains = n_chains)
  mcse_loopkg <- reff_correct_mcse(mcse_reff1, r_eff_lik, na_on_fail = TRUE)
  lw <- as.matrix(lo$psis_object$log_weights)
  infl <- lapply(seq_len(ncol(ll)), function(i)
    .lb_infl_mcse(ll[, i], n_chains = n_chains, log_w = lw[, i]))
  mcse <- vapply(infl, `[[`, numeric(1), "mcse")
  r_eff <- vapply(infl, `[[`, numeric(1), "r_eff")
  list(elpd = elpd, mcse = mcse, k = k, mcse_reff1 = mcse_reff1,
       mcse_loopkg = mcse_loopkg, r_eff = r_eff, r_eff_lik = r_eff_lik,
       psis_loo = lo)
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

#' Normalized raw moments `E[(tau / y)^m]` of a standardized Pareto
#' truncated to `[1, y]`, from `log(y)`.
#'
#' Every moment of `tau / y` is in `(0, 1]`, so the result is finite for
#' a truncation point `y` whose own powers are above the largest double.
#' With `q = y^(-1/k)`:
#' `E[(tau/y)^m | tau <= y] = (q - y^(-m)) / ((m k - 1) (1 - q))`, the
#' moment of [trunc_pareto_raw_moments()] divided by `y^m`.  The
#' L'Hopital limit at `k = 1/m` is `m log(y) y^(-m) / (1 - y^(-m))`.
#' `k <= 0` and `log_y <= 0` have no Pareto form and give NA.
#' @noRd
trunc_pareto_log_scaled_moments <- function(k, log_y, m_max = 4L) {
  na_ret <- rep(NA_real_, m_max)
  if (!is.finite(k) || !is.finite(log_y) || k <= 0 || log_y <= 0)
    return(na_ret)
  q <- exp(-log_y / k)
  denom <- 1 - q
  if (!is.finite(denom) || denom <= 0) return(na_ret)
  out <- numeric(m_max)
  for (m in seq_len(m_max)) {
    y_m <- exp(-m * log_y)
    if (abs(m * k - 1) < 1e-6) {
      out[m] <- m * log_y * y_m / (1 - y_m)
    } else {
      out[m] <- (q - y_m) / ((m * k - 1) * denom)
    }
    if (!is.finite(out[m]) || out[m] < 0) return(na_ret)
  }
  out
}

#' The effective truncation point of the standardized Pareto, with its
#' log and the name of the bound that sets it.
#'
#' `tau_eff = min(tau_phys, n_cap^k)` with `tau_phys = 1 + k T / sigma`.
#' The finite-sample cap `n_cap^k` is `tau_M` for the default rule
#' (`n_cap = 1 / (1 - 0.95^(1/M))`, [truncgpd_cap_log_n()]).
#' `tau_eff` is `Inf` when the cap is above the largest double; `log_tau`
#' stays finite, and the moment helpers read it.  `cap_label` names the
#' cap in `src`.  The function is for `k > 0`: the exponential limit and
#' a negative `k` do not truncate at a Pareto bound.
#' @noRd
trunc_gpd_tau_eff <- function(k, sigma, t_physical, n_cap, cap_label = "tau_M") {
  no_phys <- !is.finite(t_physical) || t_physical <= 0
  tau_cap <- n_cap^k
  log_tau_cap <- k * log(n_cap)
  if (no_phys) {
    tau_phys <- Inf
    log_tau_phys <- Inf
    src_base <- paste(cap_label, "(no physical bound)")
  } else {
    a <- k * t_physical / sigma
    tau_phys <- 1 + a
    ## `log1p()` of an argument at or below -1 is not a number, and a
    ## `tau_phys` at or below 1 takes the cap branch below, so the log
    ## of the physical bound is only needed above 1.
    log_tau_phys <- if (is.finite(tau_phys) && tau_phys > 1) log1p(a) else Inf
    src_base <- NA_character_
  }
  if (!is.finite(tau_phys) || tau_phys <= 1)
    return(list(tau_eff = tau_cap, log_tau = log_tau_cap,
                src = if (no_phys) src_base
                      else paste(cap_label, "(tau_phys not usable)")))
  if (tau_phys <= tau_cap)
    return(list(tau_eff = tau_phys, log_tau = log_tau_phys,
                src = "physical (p_max informative)"))
  list(tau_eff = tau_cap, log_tau = log_tau_cap,
       src = paste(cap_label, "(p_max too loose)"))
}

## The finite-sample cap rules of [truncgpd_mcse()]. A rule caps the
## standardized tail variable `tau` at `n^k`; `truncgpd_cap_log_n()`
## gives `log n` for `S` draws and the tail length `M`.
##
##   q<digits> `n = 1 / (1 - q^(1/M))` with `q = 0.<digits>` (`q95`:
##             `q = 0.95`). The cap is the quantile `q` of the largest of
##             the `M` tail draws, a level that does not change with `S`.
##   s_pow_k   `n = S`, the cap `S^k`. It is the quantile
##             `(1 - 1/S)^M` (about `1 - M/S`) of the largest of the `M`
##             tail draws, so its level changes with `S`.
##
## The main fields use LB_TRUNCGPD_DEFAULT_CAP; its cap is `tau_M`
## (about `(19.5 M)^k` for `q95`). The default `cap_label = "tau_M"` of
## the moment helpers and the documents assume `q95`; change them with
## the constant.
LB_TRUNCGPD_CAPS <- c("s_pow_k", "q90", "q95", "q99")
LB_TRUNCGPD_DEFAULT_CAP <- "q95"

## The largest log gap between the largest draw and a hard bound of
## [truncgpd_mcse()] that rounding can give. A larger gap names the hard
## bound "violated" in `truncation_source`.
LB_HARD_BOUND_TOL_LOG <- 1e-8

## The level `q` of a rule `q<digits>`, or an error. The digits must give
## `0 < q < 1`. There are at least two digits, and a digit after the
## second is not a trailing 0, so that one level has one name (`q90`,
## `q995`; not `q9`, `q900`).
#' @noRd
.lb_cap_level <- function(rule) {
  m <- regmatches(rule, regexec("^q([0-9]{2}([0-9]*[1-9])?)$", rule))[[1L]]
  q <- if (length(m) >= 2L) as.numeric(paste0("0.", m[2L])) else NA_real_
  if (!is.finite(q) || q <= 0 || q >= 1)
    stop(sprintf(paste0("unknown cap rule '%s' (use s_pow_k or q<digits>: ",
                        "two or more digits, 0 < 0.<digits> < 1, no ",
                        "trailing 0 after the second digit)"), rule),
         call. = FALSE)
  q
}

#' @noRd
truncgpd_cap_log_n <- function(rule, S, M) {
  if (identical(rule, "s_pow_k")) return(log(S))
  -log(-expm1(log(.lb_cap_level(rule)) / M))
}

## Check a `caps` argument: NULL or a character vector of distinct rules
## that [truncgpd_cap_log_n()] knows.
#' @noRd
.lb_check_caps <- function(caps) {
  if (is.null(caps) || !length(caps)) return(character(0))
  if (!is.character(caps) || anyNA(caps) || anyDuplicated(caps))
    stop("caps must be NULL or a character vector of distinct cap rules",
         call. = FALSE)
  for (r in setdiff(caps, "s_pow_k")) .lb_cap_level(r)
  caps
}

#' Mean and variance of a GPD truncated to `[0, T]`, in units of
#' `c = (sigma / k) tau_eff`.
#'
#' `Y / c = tau / tau_eff - 1 / tau_eff`, so with the normalized Pareto
#' moments `R_m = E[(tau / tau_eff)^m]`:
#' `E[Y/c] = R_1 - 1/tau_eff` and
#' `Var(Y/c) = R_2 - 2 R_1 / tau_eff + 1/tau_eff^2 - E[Y/c]^2`.
#' Both are finite for every `k`, because `R_m` carries `log(tau_eff)`.
#' NULL for a degenerate form: a truncation point at 1, a non-positive
#' mean or a non-positive variance.
#' @noRd
trunc_gpd_scaled_mean_var <- function(k, log_tau) {
  r <- trunc_pareto_log_scaled_moments(k, log_tau, m_max = 2L)
  if (any(!is.finite(r))) return(NULL)
  inv <- exp(-log_tau)
  mu_s <- r[1L] - inv
  var_s <- r[2L] - 2 * inv * r[1L] + inv^2 - mu_s^2
  if (!is.finite(mu_s) || mu_s <= 0 || !is.finite(var_s) || var_s <= 0)
    return(NULL)
  list(mu = mu_s, var = var_s)
}

#' Mean and variance of a GPD truncated to `[0, T]`, in units of
#' `exp(log_scale)`.
#'
#' `tau = 1 + k Y / sigma` is standardized Pareto with `alpha = 1/k`, so
#' `Y <= T` is `tau <= tau_T = 1 + k T / sigma`.  The effective truncation
#' is `tau_eff = min(tau_phys, n_cap^k)`: the smaller of the physical
#' bound and the finite-sample cap sets the truncation.  The default cap
#' is `tau_M`, the 0.95 quantile of the largest of the `M` tail draws
#' ([truncgpd_cap_log_n()]).  Then
#' `E(Y | Y <= T) = sigma/k (mu_tau - 1)` and
#' `Var(Y | Y <= T) = (sigma/k)^2 var_tau`.
#'
#' `mu` and `var` are in units of `exp(log_scale)` and
#' `exp(2 log_scale)`.  `log_scale` is 0 while the moments themselves are
#' representable, and `mu` and `var` are then the moments.  At a large
#' `k` (about 43 at `S = 4000` with the default cap), `tau_eff^2` is
#' larger than the largest double, and the function returns the moments
#' of `Y / c` with
#' `c = (sigma / k) tau_eff` and `log_scale = log(sigma/k) + log(tau_eff)`
#' ([trunc_gpd_scaled_mean_var()]).  A ratio of one degree in `Y`
#' (`sqrt(var) / mu`, the MCSE over the mean) divides the scale out, so
#' a caller of that form needs no branch.
#'
#' `tau_eff` is the truncation point, `Inf` when the cap is larger than
#' the largest double.  It is a reported diagnostic, and the moments do
#' not read it back.
#'
#' `n_cap` is the base of the cap `n_cap^k`, and `cap_label` names the
#' cap in `truncation_source` ([trunc_gpd_tau_eff()]).
#'
#' Two details: `tau_phys` has no `^(1/k)`, and a negative `k` (finite
#' upper endpoint, mapping to `alpha > 0` invalid) falls back to the
#' untruncated GPD moments.  Both match `loo::mcse_truncgpd`.
#' @noRd
trunc_gpd_mean_var <- function(k, sigma, t_physical, n_cap, cap_label = "tau_M") {
  if (!is.finite(k) || !is.finite(sigma) || !is.finite(n_cap) ||
        sigma <= 0 || n_cap <= 1)
    return(list(mu = NA_real_, var = NA_real_, tau_eff = NA_real_,
                log_scale = 0, truncation_source = NA_character_))
  no_phys <- !is.finite(t_physical) || t_physical <= 0
  ## Exponential limit at small k.
  if (abs(k) < 1e-3) {
    if (no_phys) {
      return(list(mu = sigma, var = sigma^2, tau_eff = NA_real_,
                  log_scale = 0,
                  truncation_source = paste(cap_label, "(no physical bound)")))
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
                log_scale = 0, truncation_source = "exponential_limit"))
  }
  if (k < 0) {
    return(list(mu = sigma / (1 - k),
                var = sigma^2 / ((1 - k)^2 * (1 - 2 * k)),
                tau_eff = Inf, log_scale = 0,
                truncation_source = "none (bounded tail)"))
  }
  te <- trunc_gpd_tau_eff(k, sigma, t_physical, n_cap, cap_label)
  tau_eff <- te$tau_eff
  log_tau_eff <- te$log_tau
  src <- te$src
  mu_te <- trunc_pareto_mean(k, tau_eff)
  var_te <- trunc_pareto_var(k, tau_eff)
  mu <- (sigma / k) * (mu_te - 1)
  var <- (sigma / k)^2 * var_te
  if (is.finite(mu) && is.finite(var))
    return(list(mu = mu, var = var, tau_eff = tau_eff, log_scale = 0,
                truncation_source = src))
  ## A power of `tau_eff` is above the largest double: the same moments
  ## in units of `c = (sigma / k) tau_eff`.
  sc <- trunc_gpd_scaled_mean_var(k, log_tau_eff)
  if (is.null(sc))
    return(list(mu = NA_real_, var = NA_real_, tau_eff = tau_eff,
                log_scale = 0, truncation_source = src))
  list(mu = sc$mu, var = sc$var, tau_eff = tau_eff,
       log_scale = log(sigma / k) + log_tau_eff, truncation_source = src)
}

#' Raw moments `E[Y^j]`, `j = 1..4`, of a GPD truncated to `[0, T]`, in
#' units of `exp(j log_scale)`.
#'
#' `Y = (sigma/k)(tau - 1)`, so
#' `E[Y^j] = (sigma/k)^j sum_i C(j,i) (-1)^(j-i) E[tau^i]`.  At the
#' exponential limit `Y ~ Exp(sigma)` truncated to `[0, T]` and
#' `E[Y^j | Y <= T] = sigma^j j! pgamma(T/sigma, j+1) / (1 - exp(-T/sigma))`.
#' `Y` is the excess over the threshold; the caller adds `u_thr` back.
#'
#' `log_scale` is 0 while every moment is representable, as in
#' [trunc_gpd_mean_var()].  The fourth moment carries `tau_eff^4` and so
#' reaches the largest double at about `k = 21` at `S = 4000`; above it
#' the function returns the moments of `Y / c` with
#' `c = (sigma / k) tau_eff`, `log_scale = log(sigma/k) + log(tau_eff)`.
#' The caller scales the bulk moments and the threshold by the same
#' factor; the Jensen terms of [higher_order_jensen()] are ratios of one
#' degree and do not change.  `n_cap` and `cap_label` are as in
#' [trunc_gpd_mean_var()].
#' @noRd
trunc_gpd_raw_moments <- function(k, sigma, t_physical, n_cap, cap_label = "tau_M") {
  na_ret <- list(mu = NA_real_, m2 = NA_real_, m3 = NA_real_, m4 = NA_real_,
                 tau_eff = NA_real_, log_scale = 0,
                 truncation_source = NA_character_)
  if (!is.finite(k) || !is.finite(sigma) || !is.finite(n_cap) ||
        sigma <= 0 || n_cap <= 1)
    return(na_ret)
  no_phys <- !is.finite(t_physical) || t_physical <= 0
  if (abs(k) < 1e-3) {
    if (no_phys) {
      return(list(mu = sigma, m2 = 2 * sigma^2, m3 = 6 * sigma^3,
                  m4 = 24 * sigma^4, tau_eff = NA_real_, log_scale = 0,
                  truncation_source = paste(cap_label, "(no physical bound)")))
    }
    a <- t_physical / sigma
    denom_exp <- 1 - exp(-a)
    if (!is.finite(denom_exp) || denom_exp <= 0)
      return(c(na_ret, list(truncation_source = "exponential_limit (degenerate)")))
    e_y_j <- function(j) {
      sigma^j * gamma(j + 1) * stats::pgamma(a, j + 1, lower.tail = TRUE) / denom_exp
    }
    return(list(mu = e_y_j(1), m2 = e_y_j(2), m3 = e_y_j(3), m4 = e_y_j(4),
                tau_eff = NA_real_, log_scale = 0,
                truncation_source = "exponential_limit"))
  }
  te <- trunc_gpd_tau_eff(k, sigma, t_physical, n_cap, cap_label)
  tau_eff <- te$tau_eff
  src <- te$src
  na_src <- list(mu = NA_real_, m2 = NA_real_, m3 = NA_real_, m4 = NA_real_,
                 tau_eff = tau_eff, log_scale = 0, truncation_source = src)
  s_over_k <- sigma / k
  ## `sum_i C(j,i) (-a)^(j-i) E[tau^i]` with `a = 1`, or `a = 1/tau_eff`
  ## in the units of `c`.
  binom_sum <- function(moments, a) vapply(1:4, function(j)
    sum(vapply(0:j, function(i)
      choose(j, i) * (-a)^(j - i) * moments[i + 1L], numeric(1))), numeric(1))
  e_tau <- trunc_pareto_raw_moments(k, tau_eff, m_max = 4L)
  if (all(is.finite(e_tau))) {
    e_y <- s_over_k^(1:4) * binom_sum(c(1, e_tau), 1)
    if (all(is.finite(e_y)))
      return(list(mu = e_y[1], m2 = e_y[2], m3 = e_y[3], m4 = e_y[4],
                  tau_eff = tau_eff, log_scale = 0, truncation_source = src))
  }
  ## A power of `tau_eff` is above the largest double: the same moments
  ## in units of `c = (sigma / k) tau_eff`.
  r <- trunc_pareto_log_scaled_moments(k, te$log_tau, m_max = 4L)
  if (any(!is.finite(r))) return(na_src)
  e_ys <- binom_sum(c(1, r), exp(-te$log_tau))
  if (any(!is.finite(e_ys)) || e_ys[1L] <= 0) return(na_src)
  list(mu = e_ys[1], m2 = e_ys[2], m3 = e_ys[3], m4 = e_ys[4],
       tau_eff = tau_eff, log_scale = log(s_over_k) + te$log_tau,
       truncation_source = src)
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
#' on the top-M exceedances, truncated at `tau_eff = min(tau_phys, tau_M)`,
#' and combined with the empirical bulk into
#' `mcse_log = sqrt(v_total / S) / mu_total`.  The leading-order Jensen
#' bias is `-mcse_log^2 / 2`.  The finite-sample bound
#' `tau_M = (1 - 0.95^(1/M))^(-k)`, about `(19.5 M)^k`, is the 0.95
#' quantile of the largest of the `M` tail draws on the standardized
#' Pareto scale.
#'
#' Two invariants:
#'
#' * The GPD fit must run on the raw summand.  Do not pass a
#'   Pareto-smoothed sample.
#' * `p_max` is the physical upper bound of `exp(log_lik)`, which is
#'   family-specific (1 for the bounded discrete families,
#'   `dpois(y_i, y_i)` for poisson and negbinomial, `Inf` or the
#'   `sigma_min` soft bound for gaussian and student).  When the caller
#'   also has the leverage-aware hybrid bound
#'   `min(p_max, max_s exp(log_lik_s^full))`, it passes it as
#'   `p_max_alt` and gets a parallel `_hybrid` set from the same GPD fit.
#'
#' # Large k
#'
#' With `p_max = Inf` the truncation point is the finite-sample cap
#' `tau_eff = tau_M`, and `tau_eff^2` is above the largest double at
#' about `k = 43` for `S = 4000`.  The tail moments are therefore computed on
#' the log scale, in units of `c = (sigma / k) tau_eff`
#' (`trunc_gpd_mean_var()`), and the bulk takes the same units.
#' `mcse_log` and the Jensen terms are ratios of one degree in `X`, so
#' they stay finite for every `k` whose `mcse_log` is representable.
#' `tau_eff` and `tau_eff_hybrid` are the truncation points themselves
#' and are `Inf` where `tau_M` is above the largest double (`k` above
#' about 86.4 at `S = 4000`); they are reported diagnostics, and no field is
#' derived from them.  The predictor is not validated for `k` above
#' about 1.
#'
#' @param log_lik numeric S-vector of raw per-draw log-likelihood values.
#'   Fewer than 50 finite values give an all-NA result.
#' @param p_max physical upper bound on `exp(log_lik)`; `Inf` for
#'   unbounded support.  A finite positive `p_max` below the largest draw
#'   by more than rounding is replaced by the largest draw, or, with
#'   `p_max_soft = TRUE`, dropped.  `truncation_source` then gives the
#'   reason: `"hard bound below draw"`, `"hard bound violated"` (a log
#'   gap above `LB_HARD_BOUND_TOL_LOG`) or `"soft bound below draw"`, for
#'   example `"largest draw (hard bound below draw)"`.
#' @param p_max_alt optional second bound (the hybrid); `NULL`, a
#'   non-finite or a non-positive value leaves every `_hybrid` field `NA`.
#'   A value below the largest draw is replaced by the bound of the
#'   physical branch, and `"; hybrid bound below draw"` is added to
#'   `truncation_source_hybrid`.
#' @param caps optional character vector of additional finite-sample cap
#'   rules: `"q<digits>"` or `"s_pow_k"`.  `"q95"` caps the standardized
#'   tail variable at the 0.95 quantile of the largest of the `M` tail
#'   draws, `(1 - 0.95^(1/M))^(-k)`, with the tail length
#'   `M = min(floor(0.2 S), floor(3 sqrt(S)))`, at least 5; this is the
#'   cap `tau_M` of the main fields.  `"s_pow_k"` is the cap `S^k`.  Each
#'   rule uses the same GPD fit and the same bounds, and adds eight fields
#'   with the suffix `_<rule>`.  `NULL` (the default) adds no field.
#' @param r_eff relative efficiency `ESS / S` of the summand, one
#'   positive number.  It divides the draw count in the variance:
#'   `mcse_log = sqrt(v_total / (S r_eff)) / mu_total`, so every MCSE
#'   field is `1 / sqrt(r_eff)` and every leading-order bias field
#'   `1 / r_eff` times its value at `r_eff = 1`.  The tail length `M`, the
#'   cap `tau_M` and the higher-order Jensen fields do not change.  The
#'   default 1 gives the plain-`S` value.
#' @param p_max_soft `TRUE` when `p_max` is an estimate (the gaussian and
#'   student bound from a quantile of the residual SD), `FALSE` (the
#'   default) when it is exact (a family bound or the cell's own bound).
#' @return list of 17 fields, plus eight fields per rule of `caps`.  The
#'   estimator module adds its own `_<id>` suffix to each name
#'   (`mcse_truncgpd_brute` and so on).  Fields: `mcse_truncgpd`,
#'   `bias_jensen_truncgpd`, `truncation_source`, `k_truncgpd`,
#'   `sigma_truncgpd`, `threshold_u`, `tau_eff`, the four `_hybrid`
#'   counterparts, `bias_jensen_higher_truncgpd`(`_hybrid`) and
#'   `skew_corr_truncgpd` / `kurt_corr_truncgpd` (`_hybrid`).  The fields
#'   of a rule `r` are `mcse_truncgpd_<r>`, `bias_jensen_truncgpd_<r>`,
#'   `truncation_source_<r>`, `tau_eff_<r>` and the same four with
#'   `_hybrid_<r>`.
#' @examples
#' set.seed(1)
#' truncgpd_mcse(rnorm(4000, -2, 1), p_max = 1)$mcse_truncgpd
#' truncgpd_mcse(rnorm(4000, -2, 1), caps = "q95")$mcse_truncgpd_q95
#' @export
truncgpd_mcse <- function(log_lik, p_max = Inf, p_max_alt = NULL,
                          caps = NULL, r_eff = 1, p_max_soft = FALSE) {
  caps <- .lb_check_caps(caps)
  if (!(isTRUE(p_max_soft) || isFALSE(p_max_soft)))
    stop("truncgpd_mcse(): p_max_soft must be TRUE or FALSE")
  r_eff <- suppressWarnings(as.numeric(r_eff))
  if (length(r_eff) != 1L || !is.finite(r_eff) || r_eff <= 0)
    stop(sprintf("truncgpd_mcse(): r_eff must be one positive number, not %s",
                 paste(format(r_eff), collapse = " ")))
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
  cap_fields <- function(r, m_p, mv_p, m_a, mv_a) {
    stats::setNames(
      list(m_p$mcse_log, m_p$bias_pred, mv_p$truncation_source,
           mv_p$tau_eff, m_a$mcse_log, m_a$bias_pred,
           mv_a$truncation_source, mv_a$tau_eff),
      sprintf(c("mcse_truncgpd_%s", "bias_jensen_truncgpd_%s",
                "truncation_source_%s", "tau_eff_%s",
                "mcse_truncgpd_hybrid_%s", "bias_jensen_truncgpd_hybrid_%s",
                "truncation_source_hybrid_%s", "tau_eff_hybrid_%s"), r))
  }
  na_m <- list(mcse_log = NA_real_, bias_pred = NA_real_)
  na_mv <- list(tau_eff = NA_real_, truncation_source = NA_character_)
  for (r in caps) na_row <- c(na_row, cap_fields(r, na_m, na_mv, na_m, na_mv))
  log_lik <- as.numeric(log_lik)
  if (length(log_lik) < 50L || any(!is.finite(log_lik))) return(na_row)
  l_max <- max(log_lik)
  scale <- exp(l_max)
  s_draws <- length(log_lik)
  ## Fit the GPD to the top-M exceedances with loo's wip prior, for
  ## consistency with the internals of `posterior::pareto_khat`.
  m <- .lb_tail_length(s_draws)
  l_sorted <- sort(log_lik)
  x_sorted <- exp(l_sorted - l_max)             # numerical stability
  u_thr <- x_sorted[s_draws - m]
  l_u <- l_sorted[s_draws - m]
  ## Every difference from the threshold comes from the log values
  ## ([.lb_exceed_log()]): the tail exceedances, the distances to the
  ## bounds and the deviations of the bulk. Near the bound 1, `x` has
  ## ties, and `x - u_thr` is 0 where the log values differ.
  exc <- .lb_exceed_log(l_sorted[(s_draws - m + 1):s_draws], l_u, l_max)
  exc <- exc[exc > 0]
  if (length(exc) < 5L) return(na_row)
  fit <- tryCatch(loo::gpdfit(exc, wip = TRUE), error = function(e) NULL)
  if (is.null(fit) || !is.finite(fit$k) || !is.finite(fit$sigma))
    return(na_row)
  ## Both bounds share the GPD fit; only `t_physical` differs.  The cap
  ## `tau_M = n_main^k` is applied per bound inside `trunc_gpd_mean_var()`.
  n_main <- exp(truncgpd_cap_log_n(LB_TRUNCGPD_DEFAULT_CAP, s_draws, m))
  ## A finite positive bound below the largest draw
  ## ([.lb_bound_below_draw()]; a bound at the draw within rounding is
  ## kept):
  ## * a hard physical bound: the largest draw replaces it. A gap above
  ##   `LB_HARD_BOUND_TOL_LOG` is not rounding; its source says
  ##   "violated";
  ## * a soft physical bound (`p_max_soft`) does not hold in this fold:
  ##   the physical branch drops it, and the cap `tau_M` applies;
  ## * the hybrid bound: the hybrid branch uses the bound of the
  ##   physical branch.
  ## `name_phys()` and `name_alt()` name these cases in
  ## `truncation_source`.
  below_draw <- function(p) .lb_bound_below_draw(p, l_max)
  t_physical <- .lb_bound_dist(p_max, l_u, l_max)
  phys_below <- below_draw(p_max)
  phys_why <- if (!phys_below) NA_character_
              else if (p_max_soft) "soft bound below draw"
              else if (l_max - log(p_max) > LB_HARD_BOUND_TOL_LOG)
                "hard bound violated"
              else "hard bound below draw"
  if (phys_below)
    t_physical <- if (p_max_soft) Inf else .lb_exceed_log(l_max, l_u, l_max)
  name_phys <- function(mv) {
    src <- mv$truncation_source
    if (!phys_below || is.na(src)) return(mv)
    no_phys <- grepl("(no physical bound)", src, fixed = TRUE)
    mv$truncation_source <-
      if (identical(src, "physical (p_max informative)"))
        sprintf("largest draw (%s)", phys_why)
      else if (no_phys) sub("(no physical bound)", sprintf("(%s)", phys_why),
                            src, fixed = TRUE)
      else paste0(src, "; ", phys_why)
    mv
  }
  alt_below <- FALSE
  name_alt <- function(mv) {
    if (!alt_below || is.na(mv$truncation_source)) return(mv)
    mv <- name_phys(mv)
    mv$truncation_source <- paste0(mv$truncation_source,
                                   "; hybrid bound below draw")
    mv
  }
  x_bulk <- x_sorted[1:(s_draws - m)]
  ## `y_bulk = x_bulk - u_thr` from the log values: its variance and its
  ## mean give `v_bulk` and the between-part term without the ties of
  ## `x_bulk`. The raw moments of the higher-order Jensen terms keep the
  ## precision of `x`.
  y_bulk <- .lb_exceed_log(l_sorted[1:(s_draws - m)], l_u, l_max)
  mu_bulk <- mean(x_bulk)
  ybar_bulk <- mean(y_bulk)
  v_bulk <- stats::var(y_bulk)
  p_tail <- m / s_draws
  m1_bulk <- mu_bulk
  m2_bulk <- mean(x_bulk^2)
  m3_bulk <- mean(x_bulk^3)
  m4_bulk <- mean(x_bulk^4)
  combine_to_mcse <- function(mv) {
    if (!is.finite(mv$mu) || !is.finite(mv$var))
      return(list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE))
    ## The tail moments are in units of `exp(mv$log_scale)`, which is 1
    ## unless a power of `tau_eff` is above the largest double. The bulk
    ## and the threshold take the same units, and `mcse_log` is a ratio
    ## of one degree, so the unit divides out.
    f <- exp(-(mv$log_scale %||% 0))
    if (!is.finite(f))
      return(list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE))
    mu_tail_x <- u_thr * f + mv$mu
    v_tail_x <- mv$var
    mu_bulk_s <- mu_bulk * f
    v_bulk_s <- v_bulk * f^2
    mu_total <- (1 - p_tail) * mu_bulk_s + p_tail * mu_tail_x
    ## `mu_bulk_s - mu_tail_x`, with both parts measured from the
    ## threshold.
    between <- (1 - p_tail) * p_tail * (ybar_bulk * f - mv$mu)^2
    v_total <- (1 - p_tail) * v_bulk_s + p_tail * v_tail_x + between
    if (!is.finite(v_total) || v_total <= 0 || mu_total <= 0)
      return(list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE))
    ## `r_eff` divides the draw count in the variance only; the tail
    ## length, the cap and the higher-order Jensen terms keep `S`.
    mcse_log <- sqrt(v_total / (s_draws * r_eff)) / mu_total
    list(mcse_log = mcse_log, bias_pred = -mcse_log^2 / 2, ok = TRUE)
  }
  combine_to_higher_jensen <- function(mv_raw) {
    if (!is.finite(mv_raw$mu) || !is.finite(mv_raw$m2) ||
          !is.finite(mv_raw$m3) || !is.finite(mv_raw$m4))
      return(higher_order_jensen(NA, NA, NA, NA, s_draws))
    ## `E[Y^j]` is in units of `exp(j log_scale)`; the threshold and the
    ## bulk moments take the same units. Every term of
    ## `higher_order_jensen()` is a ratio of one degree in X, so the
    ## unit divides out.
    f <- exp(-(mv_raw$log_scale %||% 0))
    if (!is.finite(f) || !is.finite(f^4))
      return(higher_order_jensen(NA, NA, NA, NA, s_draws))
    ## E[X_tail^j] = sum_i C(j,i) u_thr^(j-i) E[Y^i].
    e_y_full <- c(1, mv_raw$mu, mv_raw$m2, mv_raw$m3, mv_raw$m4)
    u_s <- u_thr * f
    m_tail <- numeric(4)
    for (j in 1:4) {
      coef <- vapply(0:j,
                     function(i) choose(j, i) * u_s^(j - i) * e_y_full[i + 1],
                     numeric(1))
      m_tail[j] <- sum(coef)
    }
    m1_x <- (1 - p_tail) * (m1_bulk * f) + p_tail * m_tail[1]
    m2_x <- (1 - p_tail) * (m2_bulk * f^2) + p_tail * m_tail[2]
    m3_x <- (1 - p_tail) * (m3_bulk * f^3) + p_tail * m_tail[3]
    m4_x <- (1 - p_tail) * (m4_bulk * f^4) + p_tail * m_tail[4]
    higher_order_jensen(m1_x, m2_x, m3_x, m4_x, s_draws)
  }
  ## ---- Physical bound branch ----
  mv_phys <- name_phys(trunc_gpd_mean_var(fit$k, fit$sigma, t_physical, n_main))
  m_phys <- combine_to_mcse(mv_phys)
  mv_phys_raw <- trunc_gpd_raw_moments(fit$k, fit$sigma, t_physical, n_main)
  h_phys <- combine_to_higher_jensen(mv_phys_raw)
  ## ---- Hybrid bound branch (optional, shares the GPD fit) ----
  use_alt <- !is.null(p_max_alt) && is.finite(p_max_alt) && p_max_alt > 0
  if (use_alt) {
    t_alt <- .lb_bound_dist(p_max_alt, l_u, l_max)
    alt_below <- below_draw(p_max_alt)
    if (alt_below) t_alt <- t_physical
    mv_alt <- name_alt(trunc_gpd_mean_var(fit$k, fit$sigma, t_alt, n_main))
    m_alt <- combine_to_mcse(mv_alt)
    mv_alt_raw <- trunc_gpd_raw_moments(fit$k, fit$sigma, t_alt, n_main)
    h_alt <- combine_to_higher_jensen(mv_alt_raw)
  } else {
    mv_alt <- list(tau_eff = NA_real_, truncation_source = NA_character_)
    m_alt <- list(mcse_log = NA_real_, bias_pred = NA_real_, ok = FALSE)
    h_alt <- higher_order_jensen(NA, NA, NA, NA, s_draws)
  }
  ## ---- More cap rules (same fit, same bounds) ----
  ## A rule replaces `n_main` in the cap by its `n`
  ## ([truncgpd_cap_log_n()]) and names the cap in `truncation_source`.
  extra <- list()
  for (r in caps) {
    n_cap <- if (identical(r, "s_pow_k")) s_draws
             else exp(truncgpd_cap_log_n(r, s_draws, m))
    lab <- if (identical(r, "s_pow_k")) "S^k" else r
    mv_p <- name_phys(trunc_gpd_mean_var(fit$k, fit$sigma, t_physical, n_cap, lab))
    if (use_alt) {
      mv_a <- name_alt(trunc_gpd_mean_var(fit$k, fit$sigma, t_alt, n_cap, lab))
      m_a <- combine_to_mcse(mv_a)
    } else {
      mv_a <- na_mv
      m_a <- na_m
    }
    extra <- c(extra, cap_fields(r, combine_to_mcse(mv_p), mv_p, m_a, mv_a))
  }
  c(list(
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
    kurt_corr_truncgpd_hybrid = h_alt$kurt), extra)
}

# ── Bounds of the brute-force summand ─────────────────────────────────
##
## With `p_max = Inf`, `tau_eff` is always the `tau_M` cap. The brute-force
## predictors use the hybrid bound instead: the smallest of the
## physical/soft bound, the full-data bound and the finite-sample bound
## `tau_M`.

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
brute_p_max <- function(family_name, y_i, sigma_min = NULL, n_g = 1L) {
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

## The bound of a cell with the field `p_max = function(y)`: the product
## of `p_max(y_i)` over the held-out observations. NULL when the cell has
## no such field (the family table of `brute_p_max()` then applies).
## `p_max(y_i)` is the largest value of p(y_i | theta) over theta.
#' @noRd
.lb_cell_p_max <- function(spec, y, obs) {
  f <- spec$p_max
  if (!is.function(f)) return(NULL)
  b <- vapply(as.integer(obs), function(i) as.numeric(f(y[i]))[1L], numeric(1))
  if (any(!is.finite(b) | b <= 0)) return(Inf)
  prod(b)
}

## The hybrid bound: `min(p_max, p_max_full)` when the full-data bound is
## finite and positive, else NA. `p_max_full` is `max_s exp(log_lik_full[s, i])`
## at the full-data draws (LOGO: the joint group density). NA leaves every
## `_hybrid` output of [truncgpd_mcse()] NA.
#' @noRd
.lb_hybrid_bound <- function(p_max, p_max_full) {
  p_max_full <- suppressWarnings(as.numeric(p_max_full))
  if (length(p_max_full) == 1L && is.finite(p_max_full) && p_max_full > 0)
    min(as.numeric(p_max), p_max_full)
  else NA_real_
}

# ── PSIS truncGPD Jensen bias predictor ───────────────────────────────

## The per-fold `bias_jensen_truncgpd_psis` of one fold's log-likelihood
## vector.
## Used for `psis` and `psis_int_*`:
##
## * the truncGPD pair of [truncgpd_mcse()] on the raw log ratios
##   `-log_lik`, with `p_max = Inf` and no hybrid bound;
## * a per-fold `r_eff` divisor, chosen by `reff`:
##   - `"infl"` (the default): the `r_eff` of the influence series of the
##     PSIS estimate, `.lb_infl_mcse()` on the normalized PSIS weights
##     (`r_eff = 1` tail length). This is the `r_eff` of the `mcse` of
##     [psis_elpd_fold()]. `log_weights` passes the PSIS log weights of
##     the fold when the caller has them; otherwise the function runs
##     `loo::psis(-log_lik, r_eff = 1)`;
##   - `"lik"`: `ESS_mean(exp(ll - max ll)) / S`, chain-reshaped when
##     `S` divides by `n_chains`;
##   both are clamped to `[1e-3, 1]`, and are 1 when the ESS fails;
## * the sign flip: `elpd_loo = -log mean(r)`, so the Jensen bias of the
##   PSIS estimate is `+mcse^2 / 2`, scaled by `1 / r_eff`.
##
## A non-finite log-likelihood gives NA.
##
## `caps` (NULL or cap rules of [truncgpd_cap_log_n()]): NULL gives the
## scalar of the default cap `tau_M`; a rule vector gives a numeric vector named
## by the rules, one predictor per rule from the same GPD fit.
#' @noRd
psis_truncgpd_bias <- function(log_lik, n_chains = 1L, caps = NULL,
                               reff = c("infl", "lik"), log_weights = NULL) {
  reff <- match.arg(reff)
  caps <- .lb_check_caps(caps)
  na_out <- if (length(caps)) stats::setNames(rep(NA_real_, length(caps)), caps)
            else NA_real_
  ll <- as.numeric(log_lik)
  if (!length(ll) || any(!is.finite(ll))) return(na_out)
  s_draws <- length(ll)
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (!length(n_ch) || is.na(n_ch) || n_ch < 1L) n_ch <- 1L
  r_eff <- if (identical(reff, "lik")) {
    lik <- exp(ll - max(ll))
    ess <- .lb_es_ess_chains(lik, n_ch)
    .lb_clip_reff(if (is.finite(ess) && ess > 0) ess / s_draws else 1.0)
  } else {
    lw <- if (!is.null(log_weights) && length(log_weights) == s_draws)
      as.numeric(log_weights)
    else tryCatch(as.numeric(stats::weights(
      suppressWarnings(loo::psis(-ll, r_eff = 1)), log = TRUE,
      normalize = TRUE)), error = function(e) NULL)
    if (is.null(lw)) 1.0
    else .lb_clip_reff(.lb_infl_mcse(ll, n_chains = n_ch, log_w = lw)$r_eff)
  }
  d <- tryCatch(truncgpd_mcse(-ll, p_max = Inf, caps = caps),
                error = function(e) NULL)
  if (is.null(d)) return(na_out)
  flip <- function(b) {
    b <- as.numeric(b)
    if (is.finite(b)) b <- b / r_eff
    -b
  }
  if (!length(caps)) return(flip(d$bias_jensen_truncgpd))
  vapply(caps, function(r) flip(d[[sprintf("bias_jensen_truncgpd_%s", r)]]),
         numeric(1))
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
#' Use `k_w < 0.7` plus the post-MM MCSE (`mcse_psis_mm`, the delta form
#' with the influence `r_eff`) as the per-rep trust diagnostic.  Do not apply a threshold to `k_F`: the per-draw `lik` is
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
#' (chain 1's draws first).  The series goes to `posterior::ess_basic()`
#' as an iterations x chains matrix, so the ESS uses the chains (split
#' chains and the between-chain variance).  `NA_real_` when the chain
#' count does not divide the length, and `NA_real_` when the ESS fails or
#' is not positive, so a caller can fall back to the uncorrected sum of
#' squares.
#'
#' [ij_total_mcse()], the per-fold MCSE [.lb_infl_mcse()] (also per half
#' in [.lb_split_infl_var()]) and the per-fold bridge terms
#' (`.lb_ij_fold_terms()`, `R/est_bridge.R`) use this definition.
#'
#' @param x numeric influence series, chain-major.
#' @param n_chains integer chain count.
#' @return `ESS(x) / length(x)`, or `NA_real_`.
#' @noRd
.lb_ij_reff <- function(x, n_chains) {
  s_draws <- length(x)
  n_ch <- as.integer(n_chains)
  if (is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L) return(NA_real_)
  ## An iterations x chains matrix: `ess_basic()` then splits each chain
  ## and uses the between-chain variance.
  e <- tryCatch(as.numeric(posterior::ess_basic(matrix(x, ncol = n_ch))),
                error = function(e) NA_real_)
  if (length(e) == 1L && is.finite(e) && e > 0) e / s_draws else NA_real_
}

#' Covariance-aware cell-total MCSE of a PSIS-family estimator
#'
#' The infinitesimal-jackknife (influence-function) cell total.
#'
#' With normalized PSIS weights `w_{i,s}` and `elpd_i = log(sum_s w_{i,s}
#' exp(ll_{i,s}))`, the influence of draw `s` on fold `i` is
#' `L_{i,s} = w_{i,s} (exp(ll_{i,s} - elpd_i) - 1)`, which sums to 0 over
#' `s`.  The per-fold MCSE at `r_eff = 1` is `sqrt(sum_s L_{i,s}^2)`;
#' the `mcse` of [psis_elpd_fold()] divides the sum by the clipped
#' `r_eff` of `L_i`.  For the cell total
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
