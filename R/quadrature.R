## quadrature.R --- one Gauss-Hermite rule and one CCD design.
##
## The CCD is the design of GPstuff `gp_ia.m`, `int_method = 'CCD'`,
## i.e. the INLA integration scheme of Rue, Martino and Chopin 2009 §6.5.
##
## ── Why the Gauss-Hermite weights use the closed form ────────────────
##
## The Golub-Welsch method (Golub and Welsch 1969) takes the weights from
## the first component of each eigenvector of the Jacobi matrix.  Those
## components are ~1e-40 for the outer nodes and are rounding noise, so
## the rule loses accuracy without a warning as n grows (relative error of the
## m = n-1 moment test: 2.8e-14 at n = 40, 1.6e-02 at n = 60, 1.0e+00 at
## n = 120).  The closed-form recurrence does not have this defect.
## `inst/stan/gauss_hermite.stanfunctions` is the canonical Stan rule and
## also uses the closed form.  This file uses the closed form too, so that
## the R rule and the Stan rule agree at every n.

# ── Gauss-Hermite: nodes and closed-form log weights ─────────────────

#' log |H_m(x)| for the physicists' Hermite polynomial.
#'
#' Transcription of `log_hermite_abs` in
#' `inst/stan/gauss_hermite.stanfunctions`.  The recurrence is
#' `H_0 = 1`, `H_1 = 2x`, `H_{k+1} = 2x H_k - 2k H_{k-1}`, carried with an
#' explicit log scale so that intermediates cannot overflow
#' (`H_119(10) ~ 1e180`).  Scalar, to keep the arithmetic identical to the
#' Stan loop.
#'
#' @param x numeric scalar.
#' @param m integer degree.
#' @return `log(abs(H_m(x)))`.
#' @noRd
gh_log_hermite_abs <- function(x, m) {
  if (m == 0L) return(0)
  hm1 <- 1
  h <- 2 * x
  ls <- 0
  if (m >= 2L) {
    for (k in 1:(m - 1L)) {
      hn <- 2 * x * h - 2 * k * hm1
      hm1 <- h
      h <- hn
      if (abs(h) > 1e100) {
        h <- h * 1e-100
        hm1 <- hm1 * 1e-100
        ls <- ls + 100 * log(10)
      }
    }
  }
  ls + log(abs(h))
}

#' Physicists' Gauss-Hermite rule of order n.
#'
#' Nodes are the eigenvalues of the symmetric Jacobi matrix with
#' off-diagonal `sqrt(i / 2)` (accurate at every n).  Log weights come
#' from `w_k = 2^(n-1) n! sqrt(pi) / (n^2 H_{n-1}(x_k)^2)`, in log space.
#' Transcription of `gh_rule` in `inst/stan/gauss_hermite.stanfunctions`.
#'
#' @param n integer, number of nodes.
#' @return list with `x` (ascending nodes) and `lw` (log weights).
#' @noRd
gh_rule_phys <- function(n) {
  n <- as.integer(n)
  jm <- matrix(0, n, n)
  if (n > 1L) {
    i <- seq_len(n - 1L)
    b <- sqrt(i / 2)
    jm[cbind(i, i + 1L)] <- b
    jm[cbind(i + 1L, i)] <- b
  }
  x <- sort(eigen(jm, symmetric = TRUE, only.values = TRUE)$values)
  lc <- (n - 1) * log(2) + lgamma(n + 1) + 0.5 * log(pi) - 2 * log(n)
  lw <- lc - 2 * vapply(x, gh_log_hermite_abs, numeric(1), m = n - 1L)
  list(x = x, lw = lw)
}

#' Relative error of the `m = n - 1` moment test of a physicists' rule.
#'
#' `sum_k w_k x_k^(2m) = Gamma(m + 1/2)` is exact for `m <= n - 1`.  This
#' is the test of `gh_rule_ok` in `inst/stan/gauss_hermite.stanfunctions`.
#' It detects noise weights.  The other check, `sum(w) == sqrt(pi)`, stays
#' correct to 1e-15 at every n and cannot detect noise weights.
#'
#' @param x physicists' nodes.
#' @param lw physicists' log weights.
#' @return relative error, a non-negative scalar.
#' @noRd
gh_moment_rel_err <- function(x, lw) {
  n <- length(x)
  m <- n - 1L
  ## The m = 0 term is 0. Written out, because a node at 0 makes
  ## `2 * m * log(abs(x))` the product `0 * -Inf`, which is NaN.
  tm <- if (m == 0L) lw else lw + 2 * m * log(abs(x))
  mx <- max(tm)
  lse <- mx + log(sum(exp(tm - mx)))
  abs(exp(lse - lgamma(m + 0.5)) - 1)
}

#' Gauss-Hermite quadrature rule
#'
#' One rule for the whole package.  Nodes come from the Jacobi
#' matrix.  Weights come from the closed-form Hermite recurrence and not
#' from the eigenvectors, so the rule matches
#' `inst/stan/gauss_hermite.stanfunctions` at every node count and keeps
#' its accuracy as `n` grows.
#'
#' Two conventions:
#'
#' * `probabilists = TRUE` (default) integrates against the normal
#'   density: `int f(t) N(t | mu, sigma^2) dt ~= sum_k w_k f(x_k)`, with
#'   `x_k = mu + sigma sqrt(2) z_k` and `w_k = wp_k / sqrt(pi)`, where
#'   `(z_k, wp_k)` is the physicists' rule.  The weights sum to 1.
#' * `probabilists = FALSE` returns the physicists' rule itself:
#'   `int f(x) exp(-x^2) dx ~= sum_k w_k f(x_k)`.  The weights sum to
#'   `sqrt(pi)`.  `mu` and `sigma` must then keep their defaults.
#'
#' @param n integer `>= 1`, number of nodes.
#' @param mu numeric, mean of the normal (probabilists' rule only).
#' @param sigma numeric `> 0`, standard deviation of the normal
#'   (probabilists' rule only).
#' @param probabilists logical, see above.
#' @return list with `nodes`, `weights` and `log_weights`, each of length
#'   `n`, with the nodes in ascending order.
#' @examples
#' gh <- gauss_hermite(5)
#' sum(gh$weights)                 # 1
#' sum(gh$weights * gh$nodes^2)    # 1 = E[X^2] under N(0, 1)
#' @export
gauss_hermite <- function(n, mu = 0, sigma = 1, probabilists = TRUE) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L) stop("`n` must be an integer >= 1")
  if (!isTRUE(probabilists) && !isFALSE(probabilists))
    stop("`probabilists` must be TRUE or FALSE")
  if (!is.numeric(mu) || length(mu) != 1L || !is.finite(mu))
    stop("`mu` must be a finite scalar")
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0)
    stop("`sigma` must be a finite positive scalar")
  gh <- gh_rule_phys(n)
  if (!probabilists) {
    if (mu != 0 || sigma != 1)
      stop("`mu` and `sigma` apply to the probabilists' rule only")
    return(list(nodes = gh$x, weights = exp(gh$lw), log_weights = gh$lw))
  }
  lw <- gh$lw - 0.5 * log(pi)
  list(nodes = mu + sigma * sqrt(2) * gh$x, weights = exp(lw), log_weights = lw)
}

## Node-reuse cache.  Package-local; never `.GlobalEnv`.
.lb_gh_cache <- new.env(parent = emptyenv())

#' Cached Gauss-Hermite rule for node reuse
#'
#' Same rule and same return value as [gauss_hermite()], memoized in a
#' package-local environment.  Use it where one rule is evaluated many
#' times inside one task, for example the `n_gh = 120` integrated-LOO
#' marginals, where the full and the leave-one-out integral of each
#' subject reuse the same node set.
#'
#' The cache holds the rule only.  The estimator does any adaptive
#' re-centering of the nodes.  The node count comes from
#' the caller (for a cell, `spec$adapter_opts$gh_nodes`).
#'
#' @inheritParams gauss_hermite
#' @return the same list as [gauss_hermite()].
#' @export
gauss_hermite_cached <- function(n, mu = 0, sigma = 1, probabilists = TRUE) {
  key <- sprintf("%d|%.17g|%.17g|%d", as.integer(n), mu, sigma,
                 as.integer(isTRUE(probabilists)))
  hit <- .lb_gh_cache[[key]]
  if (!is.null(hit)) return(hit)
  rule <- gauss_hermite(n, mu = mu, sigma = sigma, probabilists = probabilists)
  assign(key, rule, envir = .lb_gh_cache)
  rule
}

#' Product Gauss-Hermite rule in d dimensions
#'
#' `n^d` nodes and weights, the tensor product of [gauss_hermite()].  A
#' product rule is exact for every monomial whose per-coordinate degree is
#' `<= 2n - 1`, against total degree 4 or 5 for the composite design of
#' [ccd_design()].  It is the better rule up to about `d = 4`, where
#' `n^d` is still small.
#'
#' @param d integer `>= 1`, dimension.
#' @param n integer `>= 1`, nodes per coordinate.
#' @param mu,sigma,probabilists passed to [gauss_hermite()]; the same
#'   values apply to every coordinate.
#' @return list with `z` (`n^d` by `d` matrix of nodes), `omega` (weights,
#'   which sum to 1 for the probabilists' rule) and `n` (row count).
#' @export
gh_product <- function(d, n, mu = 0, sigma = 1, probabilists = TRUE) {
  d <- as.integer(d)
  if (length(d) != 1L || is.na(d) || d < 1L) stop("`d` must be an integer >= 1")
  nw <- gauss_hermite(n, mu = mu, sigma = sigma, probabilists = probabilists)
  idx <- as.matrix(expand.grid(rep(list(seq_along(nw$nodes)), d)))
  z <- matrix(nw$nodes[idx], nrow = nrow(idx), ncol = d)
  omega <- apply(matrix(nw$weights[idx], nrow = nrow(idx), ncol = d), 1L, prod)
  list(z = z, omega = omega, n = nrow(z))
}

# ── CCD: the central composite design of gp_ia.m ─────────────────────
#
# In the standardized coordinate z (theta = mode + A z, A A' = Sigma) the
# design is
#
#   1 center point               z = 0
#   2^ii factorial points        z = f0 * (+-1, ..., +-1)   (resolution V)
#   2*d star points              z = f0 * (+-sqrt(d)) e_i
#
# so every non-center point sits on the sphere of radius f0*sqrt(d).  With
# the weights omega_0 = 1 - 1/f0^2 and omega_k = 1/(m f0^2), m = number of
# non-center points, the rule integrates the standard normal exactly in
# total mass and in every second moment.

## Walsh indices, Sanchez and Sanchez (2005): column indices into the
## Sylvester Hadamard matrix that give a resolution-V fractional factorial.
CCD_WALSH <- c(
  1, 2, 4, 8, 15, 16, 32, 51, 64, 85, 106, 128, 150, 171, 219, 237,
  247, 256, 279, 297, 455, 512, 537, 557, 597, 643, 803, 863, 898,
  1024, 1051, 1070, 1112, 1169, 1333, 1345, 1620, 1866, 2048,
  2076, 2085, 2158, 2372, 2456, 2618, 2800, 2873, 3127, 3284,
  3483, 3557, 3763, 4096, 4125, 4135, 4176, 4435, 4459, 4469,
  4497, 4752, 5255, 5732, 5801, 5915, 6100, 6369, 6907, 7069,
  8192, 8263, 8351, 8422, 8458, 8571, 8750, 8858, 9124, 9314,
  9500, 10026, 10455, 10556, 11778, 11885, 11984, 13548, 14007,
  14514, 14965, 15125, 15554, 16384, 16457, 16517, 16609,
  16771, 16853, 17022, 17453, 17891, 18073, 18562, 18980,
  19030, 19932, 20075, 20745, 21544, 22633, 23200, 24167,
  25700, 26360, 26591, 26776, 28443, 28905, 29577, 32705)

## Number of factorial runs is 2^ii with ii = sum(d >= CCD_FACT_BREAKS).
CCD_FACT_BREAKS <- c(1, 2, 3, 4, 6, 7, 9, 12, 18, 22, 30, 39, 53, 70, 93)

## gp_ia.m: "Maximum number of parameters handled by CCD is 120".
CCD_MAX_DIM <- 120L

## Largest d for which the full 2^d factorial is the default (531 design
## points at d = 9).  The full factorial is centrally symmetric, so
## every odd moment is exactly 0.  The
## resolution-V fraction is not: at d = 5 the generator E = ABCD makes
## E[z1 z2 z3 z4 z5] read +1.183 instead of 0.
CCD_FULL_MAX <- 9L

#' Exponent of the factorial block: 2^ii runs.
#' @noRd
ccd_fact_exponent <- function(d, design = c("auto", "full", "fractional")) {
  design <- match.arg(design)
  stopifnot(d >= 1, d <= CCD_MAX_DIM)
  if (design == "full" || (design == "auto" && d <= CCD_FULL_MAX)) {
    if (d > 30) stop("full factorial at d > 30 is not representable")
    return(as.integer(d))
  }
  sum(d >= CCD_FACT_BREAKS)
}

#' Parity of popcount(a AND b), vectorized over `a`.
#'
#' `H0[i, j] = (-1)^popcount((i-1) AND (j-1))` is the closed form of the
#' Sylvester recursion `H0 <- [H0 H0; H0 -H0]` that gp_ia uses.  The closed
#' form avoids a 2^ii by 2^ii matrix (32768^2 at d = 93).
#' @noRd
ccd_walsh_sign <- function(a, b) {
  x <- bitwAnd(as.integer(a), as.integer(b))
  parity <- rep(0L, length(x))
  while (any(x > 0L)) {
    parity <- bitwXor(parity, bitwAnd(x, 1L))
    x <- bitwShiftR(x, 1L)
  }
  ifelse(parity == 0L, 1, -1)
}

#' Factorial block, 2^ii by d, entries +-1.
#' @noRd
ccd_factorial_design <- function(d, design = "auto") {
  ii <- ccd_fact_exponent(d, design)
  nrun <- bitwShiftL(1L, ii)
  if (ii == d) {
    return(unname(as.matrix(expand.grid(rep(list(c(1, -1)), d)))[, seq_len(d),
                                                                drop = FALSE]))
  }
  rows <- seq_len(nrun) - 1L
  cols <- CCD_WALSH[seq_len(d)]
  outer(rows, cols, ccd_walsh_sign)
}

#' Number of CCD design points
#'
#' `1` center point, `2^ii` factorial points and `2 d` star points.
#'
#' @param d integer dimension, `1 <= d <= 120`.
#' @param design `"auto"` uses the full `2^d` factorial up to `d = 9` and
#'   the resolution-V fraction beyond it; `"full"` and `"fractional"`
#'   force one of the two.
#' @return integer point count.
#' @export
ccd_n_points <- function(d, design = "auto") {
  1L + bitwShiftL(1L, ccd_fact_exponent(d, design)) + 2L * d
}

#' Unit CCD design in standardized coordinates
#'
#' Center point, factorial block and star points, in gp_ia's row order.
#' Every non-center row has squared norm `d`.
#'
#' @inheritParams ccd_n_points
#' @return numeric matrix, `ccd_n_points(d, design)` rows by `d` columns.
#' @export
ccd_unit_design <- function(d, design = "auto") {
  star <- matrix(0, nrow = 2L * d, ncol = d)
  for (i in seq_len(d)) {
    star[2L * i - 1L, i] <- sqrt(d)
    star[2L * i, i] <- -sqrt(d)
  }
  rbind(rep(0, d), ccd_factorial_design(d, design), star)
}

#' gp_ia integration weights.
#'
#' `omega` are the weights against the standard normal: `sum(omega) = 1`
#' and `sum(omega_k z_k z_k') = I`.  `delta` are gp_ia's, that is
#' `omega / dnorm(z)`, normalized so that the center point gets 1.
#' @noRd
ccd_weights <- function(d, f0 = 1.1, z = NULL, type = c("ccd", "radius"),
                        design = "auto") {
  type <- match.arg(type)
  np <- if (is.null(z)) ccd_n_points(d, design) else nrow(z)
  m <- np - 1L
  if (type == "ccd") {
    omega <- c(1 - 1 / f0^2, rep(1 / (m * f0^2), m))
  } else {
    stopifnot(!is.null(z))
    r2 <- rowSums(z^2)[-1L]
    if (any(r2 <= 0)) stop("duplicate center point in the design")
    w <- (d / m) / r2
    omega <- c(1 - sum(w), w)
  }
  z_use <- if (is.null(z)) f0 * ccd_unit_design(d, design) else z
  log_phi <- -0.5 * rowSums(z_use^2) - 0.5 * d * log(2 * pi)
  delta_raw <- omega / exp(log_phi)
  list(omega = omega, delta = delta_raw / delta_raw[1L], delta_raw = delta_raw,
       log_phi = log_phi)
}

#' Radius of the degree-4-exact ("cc5") variant.
#' @noRd
cc5_f0 <- function(d) sqrt((d + 2) / d)

#' Weights of the degree-4-exact variant, in `ccd_unit_design` row order.
#'
#' Not in gp_ia.m.  Same point set, one radius and two weight classes,
#' fixed by `E[z_i^2] = 1`, `E[z_i^4] = 3` and `E[z_i^2 z_j^2] = 1`.  On the
#' full factorial the rule is degree-5 exact, because central symmetry
#' sets to 0 the odd moments that the fraction aliases.  At `d = 1` it is the
#' 3-point Gauss-Hermite rule.
#' @noRd
cc5_weights <- function(d, design = "auto") {
  m_f <- bitwShiftL(1L, ccd_fact_exponent(d, design))
  omega <- c(2 / (d + 2),
             rep((d / (d + 2))^2 / m_f, m_f),
             rep(1 / (d + 2)^2, 2L * d))
  z <- cc5_f0(d) * ccd_unit_design(d, design)
  log_phi <- -0.5 * rowSums(z^2) - 0.5 * d * log(2 * pi)
  delta_raw <- omega / exp(log_phi)
  list(omega = omega, delta = delta_raw / delta_raw[1L], delta_raw = delta_raw,
       log_phi = log_phi)
}

#' Central composite design for Gaussian quadrature
#'
#' The one CCD of the package.  It returns the design in the standardized
#' coordinate `z`, together with the integration weights.  Map it to the
#' parameter scale in the estimator with `theta = mode + A z`, where
#' `A A' = Sigma`.  The estimator computes the factor `A`, the autoscale
#' probes and the log-density evaluations.
#'
#' @param d integer dimension, `1 <= d <= 120`.
#' @param f0 radius inflation; gp_ia's default is 1.1.  Ignored when
#'   `rule = "cc5"`, which sets `f0 = sqrt((d + 2) / d)`.
#' @param rule `"ccd"` reproduces gp_ia (exact in total mass and in every
#'   second moment); `"cc5"` is the degree-4-exact extension (degree-5 on
#'   the full factorial).
#' @param design `"auto"`, `"full"` or `"fractional"`; see
#'   [ccd_n_points()].
#' @param weights `"ccd"` gives every non-center point the weight
#'   `1 / (m f0^2)`, which assumes that they share the radius
#'   `f0 sqrt(d)`; `"radius"` generalizes to unequal radii by
#'   `omega_k ~ 1 / ||z_k||^2`.  The two agree on an unscaled design.
#' @return list with `z` (nodes, `n` by `d`), `omega` (weights against the
#'   standard normal), `delta` (gp_ia's scale, center point 1), `log_phi`
#'   (`log N(z_k | 0, I)`), `f0`, `rule`, `design` and `n`.
#' @examples
#' ccd <- ccd_design(3)
#' ccd$n                 # 1 + 2^3 + 6
#' sum(ccd$omega)        # 1
#' @export
ccd_design <- function(d, f0 = 1.1, rule = c("ccd", "cc5"),
                       design = c("auto", "full", "fractional"),
                       weights = c("ccd", "radius")) {
  rule <- match.arg(rule)
  design <- match.arg(design)
  weights <- match.arg(weights)
  d <- as.integer(d)
  if (length(d) != 1L || is.na(d) || d < 1L || d > CCD_MAX_DIM)
    stop("`d` must be an integer in [1, 120]")
  if (rule == "cc5") f0 <- cc5_f0(d)
  unit <- ccd_unit_design(d, design)
  z <- f0 * unit
  w <- if (rule == "cc5") cc5_weights(d, design)
       else ccd_weights(d, f0 = f0, z = z, type = weights, design = design)
  log_phi <- -0.5 * rowSums(z^2) - 0.5 * d * log(2 * pi)
  delta_raw <- w$omega / exp(log_phi)
  list(z = z, omega = w$omega, delta = delta_raw / delta_raw[1L],
       log_phi = log_phi, f0 = f0, rule = rule, design = design,
       n = nrow(z))
}

#' Moments of a quadrature rule against the standard normal
#'
#' Use it to check what a rule is exact for.  The Gaussian targets are
#' `mass = 1`, `m2_diag = 1`, `m4_pure = 3`, `m4_cross = 1`, and 0 for
#' every odd moment and for the off-diagonal second moment.
#'
#' @param z numeric matrix of nodes, `n` by `d`.
#' @param omega numeric vector of `n` weights.
#' @return named numeric vector with `mass`, `m1_max`, `m2_diag_min`,
#'   `m2_diag_max`, `m2_off_max`, `m3_max`, `m4_pure` and `m4_cross`.
#' @export
ccd_moments <- function(z, omega) {
  z <- as.matrix(z)
  d <- ncol(z)
  m2 <- crossprod(z, omega * z)
  c(mass = sum(omega),
    m1_max = max(abs(colSums(omega * z))),
    m2_diag_min = min(diag(m2)), m2_diag_max = max(diag(m2)),
    m2_off_max = if (d > 1) max(abs(m2[upper.tri(m2)])) else 0,
    m3_max = max(abs(colSums(omega * z^3))),
    m4_pure = mean(colSums(omega * z^4)),
    m4_cross = if (d > 1) {
      cr <- crossprod(z^2, omega * z^2)
      mean(cr[upper.tri(cr)])
    } else NA_real_)
}
