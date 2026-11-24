## est_mm_loo_copy.R --- loo's moment matching, copied from loo
## 2.10.1.9000 (R/loo_moment_matching.R: loo_moment_match.default,
## loo_moment_match_i, update_quantities_i; R/split_moment_matching.R:
## loo_moment_match_split). loo is GPL (>= 3), as loobench; authors of
## the copied code: the loo authors (Vehtari, Gabry, Magnusson, Yao,
## Buerkner, Paananen, Gelman and others).
##
## One change: `tail_reff`. loo gives every PSIS step of moment matching
## the ESS-based relative efficiency r_eff_i of the fold, so the tail
## length is M = ceiling(min(0.2 S, 3 sqrt(S / r_eff_i))). loobench uses
## the tail length with r_eff = 1 everywhere else (METHODS.md §1.4).
##   "one"  every PSIS step uses r_eff = 1 for the tail length
##   "ess"  loo's behavior (the copy then equals loo; a test checks it)
## r_eff_i stays for the MCSE and n_eff in both cases. Only the serial
## path (cores = 1) is copied. The loo helpers that the copy does not
## change (shift, shift_and_scale, shift_and_cov, add_step_to_total,
## importance_sampling.default, mcse_elpd, table_of_estimates and the
## warnings) are called from the loo namespace.

## The loo internals that the copy calls. `.lb_loo_mm_check()` stops
## when the installed loo has none of them, or is below
## `LB_LOO_MM_VERSION`.
LB_LOO_MM_HELPERS <- c("add_step_to_total", "shift", "shift_and_scale",
                       "shift_and_cov", "importance_sampling.default", "mcse_elpd",
                       "table_of_estimates", "throw_pareto_warnings",
                       "throw_large_kf_warning", "throw_moment_match_max_iters_warning",
                       "ps_khat_threshold")

#' @noRd
.lb_loo_fn <- function(name) utils::getFromNamespace(name, "loo")

## The loo version the copy is taken from. The moment-matching methods
## need it; the other methods of loobench run with the loo version of
## DESCRIPTION, so the bound is checked here and not at load time.
LB_LOO_MM_VERSION <- "2.10.1.9000"

## Stop with the cause when the installed loo is older than the copy or
## lacks a helper, so that an MM run cannot fail silently into its PSIS
## passthrough.
#' @noRd
.lb_loo_mm_check <- function() {
  have <- tryCatch(as.character(utils::packageVersion("loo")),
                   error = function(e) NA_character_)
  ns <- asNamespace("loo")
  miss <- LB_LOO_MM_HELPERS[!vapply(LB_LOO_MM_HELPERS, exists, logical(1), envir = ns,
                                    inherits = FALSE)]
  if (length(miss))
    stop(sprintf(paste0("loo %s lacks %s, which the moment-matching copy ",
                        "(R/est_mm_loo_copy.R) needs; install loo >= %s"),
                 have, paste(miss, collapse = ", "), LB_LOO_MM_VERSION))
  if (is.na(have) || utils::compareVersion(have, LB_LOO_MM_VERSION) < 0)
    stop(sprintf(paste0("loo %s is older than the moment-matching copy ",
                        "(R/est_mm_loo_copy.R), which follows loo %s; ",
                        "install loo >= %s"),
                 have, LB_LOO_MM_VERSION, LB_LOO_MM_VERSION))
  invisible(TRUE)
}

## One PSIS step of moment matching, with the tail rule of `tail_reff`.
#' @noRd
.lb_mm_is <- function(lr, is_method, r_eff_i, tail_reff) {
  r <- if (identical(tail_reff, "ess")) r_eff_i else 1
  suppressWarnings(.lb_loo_fn("importance_sampling.default")(
    lr, method = is_method, r_eff = r, cores = 1))
}

#' Moment matching for the folds above `k_threshold` (copy of
#' `loo::loo_moment_match.default()`, serial, with `tail_reff`)
#' @noRd
.lb_loo_moment_match <- function(x, loo, post_draws, log_lik_i,
                                 unconstrain_pars, log_prob_upars,
                                 log_lik_i_upars, max_iters = 30L,
                                 k_threshold = NULL, split = TRUE,
                                 cov = TRUE, tail_reff = "one", ...) {
  if (!(tail_reff %in% LB_MM_TAIL_REFF))
    stop(sprintf(".lb_loo_moment_match(): tail_reff \"%s\" is not known", tail_reff))
  .lb_loo_mm_check()
  if (!("psis_loo" %in% class(loo)))
    stop(".lb_loo_moment_match(): needs a psis_loo object")
  is_method <- "psis"
  S <- dim(loo)[1]
  N <- dim(loo)[2]
  if (is.null(k_threshold)) k_threshold <- .lb_loo_fn("ps_khat_threshold")(S)
  pars <- post_draws(x, ...)
  upars <- unconstrain_pars(x, pars = pars, ...)
  npars <- dim(upars)[2]
  cov <- cov && S >= 10 * npars
  orig_log_prob <- log_prob_upars(x, upars = upars, ...)

  ks <- loo$diagnostics$pareto_k
  kfs <- rep(0, N)
  I <- which(ks > k_threshold)
  mm_list <- lapply(I, function(i)
    .lb_loo_moment_match_i(i = i, x = x, log_lik_i = log_lik_i,
                           unconstrain_pars = unconstrain_pars,
                           log_prob_upars = log_prob_upars,
                           log_lik_i_upars = log_lik_i_upars,
                           max_iters = max_iters, k_threshold = k_threshold,
                           split = split, cov = cov, N = N, S = S, upars = upars,
                           orig_log_prob = orig_log_prob, k = ks[i],
                           is_method = is_method, npars = npars,
                           tail_reff = tail_reff, ...))

  ## `lb_split_done[i]` is TRUE when fold i ends with the split step, so
  ## its draws are two halves from two proposals. loo does not record this.
  split_done <- rep(FALSE, N)
  for (ii in seq_along(I)) {
    i <- mm_list[[ii]]$i
    split_done[i] <- isTRUE(mm_list[[ii]]$split_done)
    loo$pointwise[i, "elpd_loo"] <- mm_list[[ii]]$elpd_loo_i
    loo$pointwise[i, "p_loo"] <- mm_list[[ii]]$p_loo
    loo$pointwise[i, "mcse_elpd_loo"] <- mm_list[[ii]]$mcse_elpd_loo
    loo$pointwise[i, "looic"] <- mm_list[[ii]]$looic
    loo$diagnostics$pareto_k[i] <- mm_list[[ii]]$k
    loo$diagnostics$n_eff[i] <- mm_list[[ii]]$n_eff
    kfs[i] <- mm_list[[ii]]$kf
    if (!is.null(loo$psis_object))
      loo$psis_object$log_weights[, i] <- mm_list[[ii]]$lwi
  }
  if (!is.null(loo$psis_object)) {
    attr(loo$psis_object, "norm_const_log") <-
      matrixStats::colLogSumExps(loo$psis_object$log_weights)
    loo$psis_object$diagnostics <- loo$diagnostics
  }
  cols <- !(colnames(loo$pointwise) %in% c("mcse_elpd_loo", "influence_pareto_k"))
  loo$estimates <- .lb_loo_fn("table_of_estimates")(loo$pointwise[, cols, drop = FALSE])
  loo$elpd_loo <- loo$estimates["elpd_loo", "Estimate"]
  loo$p_loo <- loo$estimates["p_loo", "Estimate"]
  loo$looic <- loo$estimates["looic", "Estimate"]
  loo$se_elpd_loo <- loo$estimates["elpd_loo", "SE"]
  loo$se_p_loo <- loo$estimates["p_loo", "SE"]
  loo$se_looic <- loo$estimates["looic", "SE"]
  .lb_loo_fn("throw_pareto_warnings")(loo$diagnostics$pareto_k, k_threshold)
  if (!split) .lb_loo_fn("throw_large_kf_warning")(kfs, k_threshold)
  attr(loo, "lb_split_done") <- split_done
  loo
}

## Copy of `loo:::loo_moment_match_i()`; PSIS steps via [.lb_mm_is()].
#' @noRd
.lb_loo_moment_match_i <- function(i, x, log_lik_i, unconstrain_pars,
                                   log_prob_upars, log_lik_i_upars, max_iters,
                                   k_threshold, split, cov, N, S, upars,
                                   orig_log_prob, k, is_method, npars,
                                   tail_reff, ...) {
  uparsi <- upars
  ki <- k
  kfi <- 0
  log_liki <- log_lik_i(x, i, ...)
  S_per_chain <- NROW(log_liki)
  N_chains <- NCOL(log_liki)
  dim(log_liki) <- c(S_per_chain, N_chains, 1)
  r_eff_i <- loo::relative_eff(exp(log_liki), cores = 1)
  dim(log_liki) <- NULL
  lpd <- matrixStats::logSumExp(log_liki) - log(length(log_liki))
  is_obj <- .lb_mm_is(-log_liki, is_method, r_eff_i, tail_reff)
  lwi <- as.vector(stats::weights(is_obj))
  lwfi <- rep(-matrixStats::logSumExp(rep(0, S)), S)
  total <- list(shift = rep(0, npars), scaling = rep(1, npars),
                mapping = diag(npars))
  transforms <- list(.lb_loo_fn("shift"), .lb_loo_fn("shift_and_scale"),
                     if (cov) .lb_loo_fn("shift_and_cov"))
  add_step <- .lb_loo_fn("add_step_to_total")

  ## Try the transformations one by one; accept one when k improves,
  ## then start again from the first one (as loo).
  iterind <- 1
  while (iterind <= max_iters && ki > k_threshold) {
    if (iterind == max_iters) .lb_loo_fn("throw_moment_match_max_iters_warning")()
    accepted <- FALSE
    failed <- FALSE
    for (tf in Filter(Negate(is.null), transforms)) {
      trans <- tf(x, uparsi, lwi)
      q <- try(.lb_update_quantities_i(x, trans$upars, i = i,
                                       orig_log_prob = orig_log_prob,
                                       log_prob_upars = log_prob_upars,
                                       log_lik_i_upars = log_lik_i_upars,
                                       r_eff_i = r_eff_i, is_method = is_method,
                                       tail_reff = tail_reff, ...))
      if (inherits(q, "try-error")) {
        failed <- TRUE
        break
      }
      if (q$ki < ki) {
        uparsi <- trans$upars
        total <- add_step(total, trans, cov)
        lwi <- q$lwi
        lwfi <- q$lwfi
        ki <- q$ki
        kfi <- q$kfi
        log_liki <- q$log_liki
        iterind <- iterind + 1
        accepted <- TRUE
        break
      }
    }
    if (failed || !accepted) break
  }

  if (split && (iterind > 1)) {
    split_obj <- .lb_loo_moment_match_split(
      x, upars, cov, total$shift, total$scaling, total$mapping, i,
      log_prob_upars = log_prob_upars, log_lik_i_upars = log_lik_i_upars,
      r_eff_i = r_eff_i, is_method = is_method, tail_reff = tail_reff, ...)
    log_liki <- split_obj$log_liki
    lwi <- split_obj$lwi
    lwfi <- split_obj$lwfi
    r_eff_i <- split_obj$r_eff_i
  } else {
    dim(log_liki) <- c(S_per_chain, N_chains, 1)
    r_eff_i <- loo::relative_eff(exp(log_liki), cores = 1)
    dim(log_liki) <- NULL
  }
  elpd_loo_i <- matrixStats::logSumExp(log_liki + lwi)
  mcse_elpd_loo <- .lb_loo_fn("mcse_elpd")(ll = as.matrix(log_liki), lw = as.matrix(lwi),
                                           E_elpd = elpd_loo_i, r_eff = r_eff_i)
  list(elpd_loo_i = elpd_loo_i, p_loo = lpd - elpd_loo_i,
       mcse_elpd_loo = mcse_elpd_loo, looic = -2 * elpd_loo_i, k = ki, kf = kfi,
       n_eff = min(1.0 / sum(exp(2 * lwi)), 1.0 / sum(exp(2 * lwfi))) * r_eff_i,
       lwi = lwi, i = i, split_done = isTRUE(split && (iterind > 1)))
}

## Copy of `loo:::update_quantities_i()`; PSIS steps via [.lb_mm_is()].
#' @noRd
.lb_update_quantities_i <- function(x, upars, i, orig_log_prob, log_prob_upars,
                                    log_lik_i_upars, r_eff_i, is_method,
                                    tail_reff, ...) {
  log_prob_new <- log_prob_upars(x, upars = upars, ...)
  log_liki_new <- log_lik_i_upars(x, upars = upars, i = i, ...)
  lr <- -log_liki_new + log_prob_new - orig_log_prob
  lr[is.na(lr)] <- -Inf
  is_obj_new <- .lb_mm_is(lr, is_method, r_eff_i, tail_reff)
  is_obj_f_new <- .lb_mm_is(log_prob_new - orig_log_prob, is_method, r_eff_i, tail_reff)
  list(lwi = as.vector(stats::weights(is_obj_new)),
       lwfi = as.vector(stats::weights(is_obj_f_new)),
       ki = is_obj_new$diagnostics$pareto_k,
       kfi = is_obj_f_new$diagnostics$pareto_k,
       log_liki = log_liki_new)
}

## Copy of `loo:::loo_moment_match_split()`; PSIS steps via [.lb_mm_is()].
#' @noRd
.lb_loo_moment_match_split <- function(x, upars, cov, total_shift, total_scaling,
                                       total_mapping, i, log_prob_upars,
                                       log_lik_i_upars, r_eff_i, is_method,
                                       tail_reff, ...) {
  S <- dim(upars)[1]
  S_half <- as.integer(0.5 * S)
  mean_original <- colMeans(upars)
  upars_trans <- sweep(upars, 2, mean_original, "-")
  upars_trans <- sweep(upars_trans, 2, total_scaling, "*")
  if (cov) upars_trans <- tcrossprod(upars_trans, total_mapping)
  upars_trans <- sweep(upars_trans, 2, total_shift + mean_original, "+")
  attributes(upars_trans) <- attributes(upars)
  upars_trans_inv <- sweep(upars, 2, mean_original + total_shift, "-")
  if (cov) upars_trans_inv <- tcrossprod(upars_trans_inv, solve(total_mapping))
  upars_trans_inv <- sweep(upars_trans_inv, 2, total_scaling, "/")
  upars_trans_inv <- sweep(upars_trans_inv, 2, mean_original, "+")
  attributes(upars_trans_inv) <- attributes(upars)
  upars_trans_half <- upars
  take <- seq_len(S_half)
  upars_trans_half[take, ] <- upars_trans[take, , drop = FALSE]
  upars_trans_half_inv <- upars
  take <- seq_len(S)[-seq_len(S_half)]
  upars_trans_half_inv[take, ] <- upars_trans_inv[take, , drop = FALSE]
  log_prob_half_trans <- log_prob_upars(x, upars = upars_trans_half, ...)
  log_prob_half_trans_inv <- log_prob_upars(x, upars = upars_trans_half_inv, ...)
  log_liki_half <- log_lik_i_upars(x, upars = upars_trans_half, i = i, ...)
  log_det_jacobian <- sum(log(total_scaling))
  if (cov)
    log_det_jacobian <- log_det_jacobian +
      as.numeric(determinant(total_mapping, logarithm = TRUE)$modulus)
  log_prob_half_trans_inv <- log_prob_half_trans_inv - log_det_jacobian
  stable_S <- log_prob_half_trans > log_prob_half_trans_inv
  lwi_half <- -log_liki_half + log_prob_half_trans
  lwi_half[stable_S] <- lwi_half[stable_S] -
    (log_prob_half_trans[stable_S] +
       log1p(exp(log_prob_half_trans_inv[stable_S] - log_prob_half_trans[stable_S])))
  lwi_half[!stable_S] <- lwi_half[!stable_S] -
    (log_prob_half_trans_inv[!stable_S] +
       log1p(exp(log_prob_half_trans[!stable_S] - log_prob_half_trans_inv[!stable_S])))
  lr <- lwi_half
  lr[is.na(lr)] <- -Inf
  lwi_half <- as.vector(stats::weights(.lb_mm_is(lr, is_method, r_eff_i, tail_reff)))
  lr <- lwi_half + log_liki_half
  lr[is.na(lr)] <- -Inf
  lwfi_half <- as.vector(stats::weights(.lb_mm_is(lr, is_method, r_eff_i, tail_reff)))
  take <- seq_len(S_half)
  log_liki_half_1 <- log_liki_half[take, drop = FALSE]
  dim(log_liki_half_1) <- c(length(take), 1, 1)
  take <- seq_len(S)[-seq_len(S_half)]
  log_liki_half_2 <- log_liki_half[take, drop = FALSE]
  dim(log_liki_half_2) <- c(length(take), 1, 1)
  r_eff_i <- min(loo::relative_eff(exp(log_liki_half_1), cores = 1),
                 loo::relative_eff(exp(log_liki_half_2), cores = 1))
  list(lwi = lwi_half, lwfi = lwfi_half, log_liki = log_liki_half, r_eff_i = r_eff_i)
}
