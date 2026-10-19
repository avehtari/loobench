## bridge_normal.R --- the log marginal likelihood of one fit by bridge
## sampling against a fitted normal proposal (Meng and Wong 1996; Gronau
## et al. 2017). `mlbridge_marg` (R/est_integrated.R) uses it on the
## full and the fold marginal fits.
##
## Adapted from bridgesampling 1.2-1 (`bridge_sampler.matrix()`,
## `.bridge.sampler.normal()`; GPL (>= 2)), with the parts that the
## method uses only:
##
##   * the draws are on the unconstrained scale, so no transform;
##   * the first half of the chains fits the proposal `N(mean, cov)`,
##     the other half is used in the iteration;
##   * the proposal draws, as many as the iteration draws, come from a
##     seeded RNG, so the value of a fold is reproducible;
##   * `q11`, `q21` are the log density with Jacobian (`ad$log_density()`)
##     at the iteration draws and at the proposal draws; `q12`, `q22` the
##     proposal log density at the same draws. A proposal draw where the
##     log density fails or is NA counts as `-Inf` (the term is 0);
##   * the Meng-Wong iteration and the MCSE are `.lb_bb_core()` of
##     R/est_bridge.R, the one iteration of the package, with the
##     chain-aware ESS of the posterior side (`n_chains1`) and independent
##     proposal draws (`iid2 = TRUE`).
##
## Not used: warp3, repetitions, parallel cores, bounds and transforms,
## the score-matching proposal, Brobdingnag, `coda`, `mvtnorm`, `Matrix`.

## The fitted normal proposal: mean and covariance of `upars_fit`, with
## the eigenvalues floored at `1e-10` of the largest so that the
## Cholesky factor exists, and `n` draws from a seeded RNG.
#' @noRd
.lb_normal_proposal <- function(upars_fit, seed, n) {
  u <- as.matrix(upars_fit)
  p <- ncol(u)
  mu <- colMeans(u)
  ev <- eigen(stats::cov(u), symmetric = TRUE)
  top <- max(ev$values)
  if (!is.finite(top) || top <= 0)
    stop(".lb_normal_proposal: the draw covariance has no positive eigenvalue")
  floor_v <- 1e-10 * top
  vals <- pmax(ev$values, floor_v)
  sigma <- ev$vectors %*% (vals * t(ev$vectors))
  sigma <- (sigma + t(sigma)) / 2
  ch <- chol(sigma)
  z <- .lb_with_seed(seed, matrix(stats::rnorm(n * p), n, p))
  draws <- sweep(z %*% ch, 2L, mu, "+")
  colnames(draws) <- colnames(u)
  list(draws = draws, mean = mu, sigma = sigma,
       n_floored = sum(ev$values < floor_v),
       log_density = function(x) .lb_mvn_log_density(x, mu, sigma))
}

## The log density of a bundle at the rows of `upars`. The whole matrix
## is tried first; when that fails, each row alone, and a failed row is
## NA.
#' @noRd
.lb_log_density_rows <- function(ad, bundle, upars) {
  out <- tryCatch(as.numeric(ad$log_density(bundle, upars)),
                  error = function(e) NULL)
  if (!is.null(out) && length(out) == nrow(upars)) return(out)
  vapply(seq_len(nrow(upars)), function(i)
    tryCatch(as.numeric(ad$log_density(bundle, upars[i, , drop = FALSE]))[1L],
             error = function(e) NA_real_), numeric(1))
}

#' Log marginal likelihood of one fit by normal-proposal bridge sampling
#'
#' @param bundle A fit bundle with a fit object (`ad$unconstrain()` and
#'   `ad$log_density()` must work on it).
#' @param ad The adapter.
#' @param n_chains Chain count of the fit; the draws are chain-major.
#' @param seed Seed of the proposal draws.
#' @param cfg Bridge configuration (`LB_BRIDGE_DEFAULTS` names).
#' @return A list: `logml`, `mcse_logml`, `n_iter`, `converged`, `gap`,
#'   `error`, `n_neg_inf` (proposal draws with a zero target density),
#'   `n_floored` (floored covariance eigenvalues).
#' @noRd
.lb_normal_bridge_logml <- function(bundle, ad, n_chains, seed, cfg = list()) {
  u <- ad$unconstrain(bundle)
  s <- nrow(u)
  nc <- as.integer(n_chains)
  if (!is.na(nc) && nc >= 2L && s %% nc == 0L) {
    per <- s %/% nc
    n_fit_ch <- nc %/% 2L
    fit_idx <- seq_len(per * n_fit_ch)
    n_iter_ch <- nc - n_fit_ch
  } else {
    fit_idx <- seq_len(round(s / 2))
    n_iter_ch <- 1L
  }
  u_fit <- u[fit_idx, , drop = FALSE]
  u_it <- u[-fit_idx, , drop = FALSE]
  prop <- .lb_normal_proposal(u_fit, seed, nrow(u_it))
  q11 <- .lb_log_density_rows(ad, bundle, u_it)
  q21 <- .lb_log_density_rows(ad, bundle, prop$draws)
  bad21 <- is.na(q21)
  q21[bad21] <- -Inf
  q12 <- prop$log_density(u_it)
  q22 <- prop$log_density(prop$draws)
  bb <- .lb_bb_core(q11 - q12, q21 - q22, cfg, n_chains1 = n_iter_ch,
                    iid2 = TRUE)
  list(logml = as.numeric(bb$log_r), mcse_logml = as.numeric(bb$mcse),
       n_iter = as.integer(bb$n_iter), converged = isTRUE(bb$converged),
       gap = as.numeric(bb$gap), error = bb$error,
       n_neg_inf = sum(bad21 | q21 == -Inf), n_floored = prop$n_floored)
}
