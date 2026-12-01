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
##   * optional (`proposal_fit = "hybrid"`): the proposal covariance is
##     the matrix geometric mean of the sample covariance and the
##     score-matching covariance from the posterior gradients at the
##     proposal-fit draws (Seyboldt, Carlson and Carpenter 2026). It
##     helps when the number of parameters is not small relative to the
##     number of proposal-fit draws.
##
## Not used: warp3, repetitions, parallel cores, bounds and transforms,
## Brobdingnag, `coda`, `mvtnorm`, `Matrix`.

## A symmetric matrix made positive definite: the eigenvalues are floored
## at `1e-10` of the largest. Returns the matrix and the number of
## floored eigenvalues; NULL when no eigenvalue is positive.
#' @noRd
.lb_pd_repair <- function(m) {
  ev <- eigen((m + t(m)) / 2, symmetric = TRUE)
  top <- max(ev$values)
  if (!is.finite(top) || top <= 0) return(NULL)
  floor_v <- 1e-10 * top
  vals <- pmax(ev$values, floor_v)
  out <- ev$vectors %*% (vals * t(ev$vectors))
  list(m = (out + t(out)) / 2, n_floored = sum(ev$values < floor_v))
}

## `m^power` of a symmetric positive definite matrix, by eigen
## decomposition.
#' @noRd
.lb_psd_power <- function(m, power) {
  ev <- eigen((m + t(m)) / 2, symmetric = TRUE)
  out <- ev$vectors %*% (pmax(ev$values, 0)^power * t(ev$vectors))
  (out + t(out)) / 2
}

## The matrix geometric mean of two positive definite matrices,
##   A # B = A^(1/2) (A^(-1/2) B A^(-1/2))^(1/2) A^(1/2),
## the Fisher-divergence-optimal combination of a covariance estimate
## and an inverse precision estimate (Seyboldt, Carlson and Carpenter
## 2026). When it is not finite, the arithmetic mean, with the
## attribute `fallback = TRUE`.
#' @noRd
.lb_geometric_mean_psd <- function(a, b) {
  out <- tryCatch({
    ah <- .lb_psd_power(a, 0.5)
    aih <- .lb_psd_power(a, -0.5)
    g <- ah %*% .lb_psd_power(aih %*% b %*% aih, 0.5) %*% ah
    (g + t(g)) / 2
  }, error = function(e) NULL)
  if (is.null(out) || any(!is.finite(out))) {
    out <- (a + b) / 2
    attr(out, "fallback") <- TRUE
  }
  out
}

## The score-matching covariance: the inverse of the covariance of the
## centred posterior scores `grads` (rows with a non-finite value are
## dropped). NULL when fewer than `ncol + 1` rows are finite. Centring
## removes the finite-sample bias of the uncentred form.
#' @noRd
.lb_score_covariance <- function(grads) {
  g <- as.matrix(grads)
  ok <- rowSums(!is.finite(g)) == 0L
  if (sum(ok) < ncol(g) + 1L) return(NULL)
  g <- sweep(g[ok, , drop = FALSE], 2L, colMeans(g[ok, , drop = FALSE]))
  prec <- .lb_pd_repair(crossprod(g) / nrow(g))
  if (is.null(prec)) return(NULL)
  list(sigma = .lb_psd_power(prec$m, -1), n_used = sum(ok))
}

## The fitted normal proposal: the mean of `upars_fit` and a covariance,
## positive definite (`.lb_pd_repair()`), and `n` draws from a seeded
## RNG. `proposal_fit = "sample"` uses the sample covariance of
## `upars_fit`; `"hybrid"` uses its matrix geometric mean with the
## score-matching covariance from `grads` (the posterior scores at the
## rows of `upars_fit`). Without enough finite gradients `"hybrid"`
## falls back to the sample covariance. `combiner` records the result:
## "none", "geometric" or "geometric_fallback_arithmetic".
#' @noRd
.lb_normal_proposal <- function(upars_fit, seed, n, grads = NULL,
                                proposal_fit = c("sample", "hybrid")) {
  proposal_fit <- match.arg(proposal_fit)
  u <- as.matrix(upars_fit)
  p <- ncol(u)
  mu <- colMeans(u)
  smp <- .lb_pd_repair(stats::cov(u))
  if (is.null(smp))
    stop(".lb_normal_proposal: the draw covariance has no positive eigenvalue")
  sigma <- smp$m
  combiner <- "none"
  n_grad <- NA_integer_
  if (identical(proposal_fit, "hybrid") && !is.null(grads)) {
    sc <- .lb_score_covariance(grads)
    if (!is.null(sc)) {
      gm <- .lb_geometric_mean_psd(smp$m, sc$sigma)
      combiner <- if (isTRUE(attr(gm, "fallback"))) "geometric_fallback_arithmetic"
                  else "geometric"
      attr(gm, "fallback") <- NULL
      sigma <- .lb_pd_repair(gm)$m
      n_grad <- as.integer(sc$n_used)
    }
  }
  ch <- chol(sigma)
  z <- .lb_with_seed(seed, matrix(stats::rnorm(n * p), n, p))
  draws <- sweep(z %*% ch, 2L, mu, "+")
  colnames(draws) <- colnames(u)
  list(draws = draws, mean = mu, sigma = sigma,
       n_floored = smp$n_floored, proposal_fit = proposal_fit,
       combiner = combiner, n_gradients_used = n_grad,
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
#' @param proposal_fit `"sample"` (sample covariance) or `"hybrid"`
#'   (geometric mean with the score-matching covariance; needs
#'   `ad$grad_log_density()`, else it falls back to `"sample"`).
#' @return A list: `logml`, `mcse_logml` (the delta form of
#'   `.lb_bb_core()`), `mcse_logml_lognormal` (its log-normal form),
#'   `n_iter`, `converged`, `gap`,
#'   `error`, `n_neg_inf` (proposal draws with a zero target density),
#'   `n_floored` (floored covariance eigenvalues), `proposal_fit`,
#'   `combiner` (`"none"`, `"geometric"`,
#'   `"geometric_fallback_arithmetic"`) and `n_gradients_used`.
#' @noRd
.lb_normal_bridge_logml <- function(bundle, ad, n_chains, seed, cfg = list(),
                                    proposal_fit = c("sample", "hybrid")) {
  proposal_fit <- match.arg(proposal_fit)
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
  grads <- if (identical(proposal_fit, "hybrid") && is.function(ad$grad_log_density))
             tryCatch(ad$grad_log_density(bundle, u_fit), error = function(e) NULL)
           else NULL
  prop <- .lb_normal_proposal(u_fit, seed, nrow(u_it), grads = grads,
                              proposal_fit = proposal_fit)
  q11 <- .lb_log_density_rows(ad, bundle, u_it)
  q21 <- .lb_log_density_rows(ad, bundle, prop$draws)
  bad21 <- is.na(q21)
  q21[bad21] <- -Inf
  q12 <- prop$log_density(u_it)
  q22 <- prop$log_density(prop$draws)
  ## The log marginal likelihood keeps the `mean(d)` MCSE form; the
  ## `d_check` form applies to the CV bridge (`.lb_bb_core()` header).
  bb <- .lb_bb_core(q11 - q12, q21 - q22, cfg, n_chains1 = n_iter_ch,
                    iid2 = TRUE, mcse_form = "mean_d")
  list(logml = as.numeric(bb$log_r), mcse_logml = as.numeric(bb$mcse),
       mcse_logml_lognormal = as.numeric(bb$mcse_lognormal),
       n_iter = as.integer(bb$n_iter), converged = isTRUE(bb$converged),
       gap = as.numeric(bb$gap), error = bb$error,
       n_neg_inf = sum(bad21 | q21 == -Inf), n_floored = prop$n_floored,
       proposal_fit = proposal_fit, combiner = prop$combiner,
       n_gradients_used = prop$n_gradients_used)
}
