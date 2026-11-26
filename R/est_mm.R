## est_mm.R --- moment matching: `psis_mm` and `psis_mm_int_<mode>`.
##
## THE ENGINE
##
## Moment matching is implicitly adaptive importance sampling (Paananen
## et al. 2021). It runs through [.lb_loo_moment_match()], a copy of
## `loo::loo_moment_match.default()` (R/est_mm_loo_copy.R) whose PSIS
## steps use the tail rule `tail_reff`, with four closures on the
## adapter:
##
##   unconstrain_pars  `ad$unconstrain()`: the unconstrained full-data
##                     draws
##   log_prob_upars    `ad$log_density()`: the log density, with the
##                     Jacobian, at unconstrained draws
##   log_lik_i_upars   `ad$log_lik_upars(bundle, obs_idx)`: the fold's
##                     log-likelihood at perturbed unconstrained draws
##   log_lik_i         the fold's log-likelihood at the original draws
##
## The call uses `max_iters = 30`, `split = TRUE`, `cov = TRUE` and
## `tail_reff = "one"`, and it runs serially. The reported values are:
##
##   elpd   `pointwise[, "elpd_loo"]` of the moment-matched loo object
##   mcse   the delta-form MCSE of the influence series of the post-MM
##          weights and the paired log-likelihood (the convention of the
##          pre-MM `mcse`, [psis_elpd_fold()]); after the split step, the
##          variance is summed over the two halves of the draws
##          ([.lb_split_infl_var()])
##   mcse_loopkg  `pointwise[, "mcse_elpd_loo"]` as loo returns it; loo has
##          already corrected it with the fold's r_eff
##   k_w    `diagnostics$pareto_k` of the moment-matched loo object
##   k_F    the Pareto-k of the integrand `lw_post + log_lik` on the
##          post-MM smoothed weights of `psis_object`. `log_lik` is the
##          fold log-likelihood at the draws behind these weights (with
##          `split = TRUE`: rows 1..S/2 transformed, rows S/2+1..S
##          original), selected by [.lb_mm_select_loglik()]. When this
##          fit fails, the truncGPD k of the same summand replaces it.
##
## This module requires the adapter member `log_lik_upars`
## (`.lb_log_lik_upars_fun()` below). `adapter_brms()` implements it
## with `fit$constrain_variables()` plus [brms_log_lik_matrix()], the
## package's single copy of the per-family log-likelihood reconstruction.
## `adapter_stan()` implements it with `generate_quantities()`. Every
## diagnostic comes from `R/diagnostics.R`: [psis_elpd_fold()] for the
## pre-MM values, [mm_gate_diagnostics()] for `k_w` / `k_F`,
## [truncgpd_mcse()] for the `k_F` fallback, `.lb_infl_mcse()` for the
## post-MM MCSE. The `_loopkg` variant of the post-MM MCSE comes from loo as
## returned. This file adds no diagnostic of its own.
##
## THE METHOD
##
## `psis_mm`     MM fires on a fold iff `k_psis > config$k_threshold`,
##               which is loo's own rule
##               (`loo:::loo_moment_match.default`: `I <- which(ks > k_threshold)`).
##               The MM answer is reported whenever it fires. There is
##               no post-MM check: `k_F` is in no PSIS + MM rule.
##
## It emits `mm_<id>_applied` and the diagnostic that made the decision,
## so the audit can apply another threshold without a re-run.
##
## THE INTEGRATED VARIANTS
##
## `psis_mm_int_<mode>` (LOO and LOGO) are `psis_mm` on the
## integrated fold log-likelihood of `R/adapter_integrated.R`. One fold
## run ([.lb_mm_fold_run()]) serves both families; its `source` argument
## selects the three inputs:
##
##   source         fold log-likelihood      log-likelihood at upars       log density
##   "conditional"  [.lb_fold_log_lik()]     `ad$log_lik_upars()`          [.lb_log_density_mm()]
##   "integrated"   [integrated_log_lik()]   [integrated_log_lik_upars()]  [.lb_log_density_mm()]
##   "isc"          [isc_log_lik()]          [isc_log_lik_upars()]         [.lb_log_density_mm()]
##
## `psis_mm_int_la_isc` uses the source `isc`: the corrected Laplace
## marginal of `psis_int_la_isc` (`R/est_isc.R`) in place of the
## integrate-loo Laplace marginal.
##
## Both log densities map a Stan domain exception to `-Inf`. The MM
## transformation can move a draw onto a constraint boundary (for
## example a zero in a `cholesky_factor_corr`), and `log_prob()` then
## throws instead of returning `-Inf`. `loo_moment_match()` accepts
## `-Inf` (the draw gets zero weight). `k_F` and the Jensen term are
## fitted on the draws with nonzero post-MM weight (`gate_finite` in
## [.lb_mm_run_loo()]). Both sources use the closures of
## [.lb_mm_int_closures()]: the log-likelihood closure does not evaluate
## these draws (the generated quantities or the brms reconstruction can
## throw on them) and returns 0 for them, and a closure error makes the
## fold a failed MM. `n_lp_inf_<id>` counts the log-density evaluations
## mapped to `-Inf`; `psis_mm` writes this count to the log only.
##
## The non-fired folds of an integrated variant report the plain
## integrated PSIS values, which are the values of `psis_int_<mode>`
## ([.lb_int_psis_fold()] is the same [psis_elpd_fold()] call).
##
## DIAGNOSTIC CONVENTION:
##   `k_w` post-MM Pareto-k of the importance weights. It is the audit
##         `%flag` of `psis_mm` on the folds where MM ran (`R/audit.R`).
##         The value comes from loo's own MM output, which fits the GPD
##         during the smoothing step. `mm_gate_diagnostics()$k_w` re-fits
##         it on the already smoothed weights and gives too low a value,
##         so this module does not use it. The rule is: fit the Pareto-k
##         to the raw summand.
##   `k_F` post-MM Pareto-k of the integrand `a_s = w_s * p(y_i|theta_s)`.
##         It is a supporting diagnostic; no flag reads it.
##   `k_<id>` = `max(k_w, k_F)` when MM ran, and the pre-MM `k_psis`
##         when it did not. The reported diagnostic is always the one of
##         the estimator that produced the reported number (same rule as
##         the `brute_mm` passthrough in `R/est_bridge.R`).

# ── Configuration ──────────────────────────────────────────────────────

## Defaults for the `config` of the MM methods. `k_threshold` is 0.7,
## the loo/brms convention. `max_iters`, `split` and `cov` are loo's
## defaults.
##
## The registry declares the threshold:
## `METHOD_REGISTRY$psis_mm$config` is `list(k_threshold = 0.7)`. This
## list is therefore the fallback for a direct call with
## `config = list()`. A sweep does not read its thresholds from here.
## `tail_reff`: the PSIS tail length inside MM ([.lb_loo_moment_match()]):
## "one" (r_eff = 1, the package convention) or "ess" (loo's ESS-based
## r_eff_i of the fold).
LB_MM_DEFAULTS <- list(k_threshold = 0.7, max_iters = 30L, split = TRUE,
                       cov = TRUE, tail_reff = "one")

## The accepted values of `tail_reff`. The MM call runs inside a
## `tryCatch()` that turns a failure into a PSIS passthrough, so a
## value outside this set must stop the caller here.
LB_MM_TAIL_REFF <- c("one", "ess")

## One `tail_reff` value, or an error that lists the accepted values.
## `who` names the source in the message.
#' @noRd
.lb_check_tail_reff <- function(value, who = "config") {
  ok <- is.character(value) && length(value) == 1L && !is.na(value) &&
    value %in% LB_MM_TAIL_REFF
  if (!ok) {
    shown <- if (is.null(value) || !length(value)) "NULL"
             else paste(utils::head(format(value), 3L), collapse = ", ")
    stop(sprintf("%s: tail_reff must be %s, not %s", who,
                 paste(sprintf("\"%s\"", LB_MM_TAIL_REFF), collapse = " or "),
                 shown), call. = FALSE)
  }
  as.character(value)
}

#' @noRd
.lb_mm_config <- function(config) {
  cfg <- utils::modifyList(LB_MM_DEFAULTS, config %||% list())
  cfg$tail_reff <- .lb_check_tail_reff(cfg$tail_reff, "moment matching")
  cfg
}

# ── Threshold arithmetic (pure; tested on synthetic inputs) ────────────

## MM fires iff the pre-MM Pareto-k exceeds the threshold. Same rule as
## `loo:::loo_moment_match.default`, so calling loo on a fold below the
## threshold is a no-op and is skipped here instead.
#' @noRd
.lb_mm_fired <- function(k_psis, k_threshold)
  isTRUE(is.finite(k_psis) && k_psis > k_threshold)

## k_max = max(k_w, k_F), NA-tolerant: an all-NA pair stays NA.
#' @noRd
.lb_mm_kmax <- function(k_w, k_F) {
  v <- c(as.numeric(k_w), as.numeric(k_F))
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  max(v)
}

## Smoothed, normalized log weights of column `i` of a loo object.
## `loo_moment_match()` overwrites this column in place for a fold it
## modified, so after the call these are the post-MM weights
## (`loo:::loo_moment_match.default`: `loo$psis_object$log_weights[, i] <- lwi`).
#' @noRd
.lb_mm_log_weights <- function(loo_obj, i = 1L) {
  po <- loo_obj$psis_object
  if (is.null(po)) return(NULL)
  lw <- tryCatch(as.matrix(stats::weights(po, log = TRUE, normalize = TRUE)),
                 error = function(e) NULL)
  if (is.null(lw) || is.null(dim(lw)) || ncol(lw) < i) return(NULL)
  as.numeric(lw[, i])
}

## The post-MM (k_w, k_F) pair of one fold. `lw_post` are the post-MM
## log weights and `log_lik` is the fold's log-likelihood at the same draws as
## these weights: the draws that loo used for the moment-matched elpd
## (see [.lb_mm_select_loglik()]). With `split = TRUE`, rows 1..S/2 are
## transformed draws and rows S/2+1..S are original draws. `lw_before`
## is not passed: its only product is `k_F_iter0`, and no column of
## this method carries it. `r_infl` is the relESS of the influence
## series ([.lb_truncgpd_rel_ess()]); the caller computes it on all
## draws, so that the chain layout and the halves of a split step stay
## in place. `NULL` computes it here, without a split.
#' @noRd
.lb_mm_gate <- function(lw_post, log_lik, n_chains, r_infl = NULL) {
  if (is.null(lw_post) || length(lw_post) != length(log_lik))
    return(list(k_F = NA_real_, bias_tg = NA_real_, bias_tg_wlik = NA_real_))
  tg <- tryCatch(truncgpd_mcse(lw_post + log_lik, p_max = Inf),
                 error = function(e) NULL)
  out <- mm_gate_diagnostics(lw_before = NULL, lw_after = lw_post,
                             log_lik = log_lik, k_truncgpd = tg$k_truncgpd,
                             n_chains = n_chains)
  ## The Jensen term of the same truncated-GPD fit, in the sign
  ## convention of the PSIS predictor (`psis_truncgpd_bias()`):
  ## `+ mcse_tg^2 / (2 r_eff)`. It is not a usable bias predictor: the MM
  ## summand has no upper bound, so the term grows without limit as k_F
  ## approaches 1. The `psis_mm` column exists to show that; the audit
  ## never reads it.
  ##
  ## `bias_tg` divides by the r_eff of the influence series of the
  ## post-MM weighted estimate (the weights `lw_post` and the paired
  ## log-likelihood; [.lb_truncgpd_rel_ess()]), by halves after the split
  ## step. `bias_tg_wlik` divides by
  ## `ESS_mean(w * lik) / S` clamped to [1e-3, 1] (`out$ess` is that ESS),
  ## a variant column. This ESS uses the chains of all draws and not the
  ## halves of a split step.
  b <- if (is.null(tg)) NA_real_ else as.numeric(tg$bias_jensen_truncgpd)
  r_wlik <- if (isTRUE(is.finite(out$ess) && out$ess > 0))
    out$ess / length(lw_post) else 1
  r_wlik <- max(min(r_wlik, 1), 1e-3)
  if (is.null(r_infl))
    r_infl <- .lb_truncgpd_rel_ess(log_lik, n_chains, log_w = lw_post)
  out$bias_tg <- if (is.finite(b)) -b / r_infl else NA_real_
  out$bias_tg_wlik <- if (is.finite(b)) -b / r_wlik else NA_real_
  out
}

## The fold log-likelihood that pairs with the post-MM weights `lw_post`.
##
## loo does not return the log-likelihood of the draws behind its post-MM
## weights. `loo:::loo_moment_match_i` computes the elpd as
## `logSumExp(log_liki + lwi)`, where `log_liki` is the log-likelihood at
## the accepted (with `split = TRUE`: the split) draws. Each candidate is
## a vector that the `log_lik_i_upars` closure returned, plus the
## log-likelihood at the original draws. The function returns the candidate that
## satisfies this identity with `elpd_mm` to `tol`. It searches from
## the last candidate to the first, because the accepted vector is
## normally the last call (the split call). If no MM step was accepted,
## the match is the log-likelihood at the original draws. If no candidate
## matches, the function returns NULL, and the caller sets `k_F` to NA.
#' @noRd
.lb_mm_select_loglik <- function(candidates, lw_post, elpd_mm, tol = 1e-8) {
  if (is.null(lw_post) || !isTRUE(is.finite(elpd_mm))) return(NULL)
  for (ll in rev(candidates)) {
    if (length(ll) != length(lw_post)) next
    e <- matrixStats::logSumExp(lw_post + ll)
    if (isTRUE(abs(e - elpd_mm) < tol)) return(as.numeric(ll))
  }
  NULL
}

## The post-MM check of one run. `ll_post = NULL` (no candidate paired
## with the weights) gives NA. With `gate_finite = TRUE` and a zero
## post-MM weight (`lw_post = -Inf`), the Pareto fits of the check use
## the draws with a finite log weight and one chain; see
## [.lb_mm_run_loo()]. The relESS of the influence series always uses all
## draws: a draw with zero weight has zero influence, and the chain
## layout and the halves of a split step (`split = TRUE`) stay in place.
#' @noRd
.lb_mm_post_gate <- function(lw_post, ll_post, n_chains, gate_finite = FALSE,
                             split = FALSE) {
  if (is.null(ll_post))
    return(list(k_F = NA_real_, bias_tg = NA_real_, bias_tg_wlik = NA_real_))
  r_infl <- .lb_truncgpd_rel_ess(ll_post, n_chains, log_w = lw_post,
                                 split = split)
  if (isTRUE(gate_finite) && !all(is.finite(lw_post))) {
    keep <- is.finite(lw_post)
    return(.lb_mm_gate(lw_post[keep], ll_post[keep], 1L, r_infl = r_infl))
  }
  .lb_mm_gate(lw_post, ll_post, n_chains, r_infl = r_infl)
}

## One [.lb_loo_moment_match()] call on one fold, plus the
## post-MM check. No Stan object is needed here: `x` is passed through to
## loo and is not used by the closures. `upars` are the unconstrained
## full-data draws, `ll_fold` the fold log-likelihood at these draws,
## `log_prob_fun(upars)` the log density at unconstrained draws and
## `ll_upars_fun(upars)` the fold log-likelihood at unconstrained draws.
##
## The `log_lik_i_upars` closure records every vector that it returns,
## so that [.lb_mm_select_loglik()] can find the log-likelihood that
## pairs with the post-MM weights. Returns `list(mm, lw_post, ll_post,
## split, k_w, k_F, bias_tg, bias_tg_wlik)`. `split` is TRUE when the
## fold ends with the split step of loo, so that rows 1..floor(S/2) and
## the other rows come from two proposals. `ll_post` is NULL when no
## candidate matched, and then `k_F`, `bias_tg` and `bias_tg_wlik` are NA.
##
## `gate_finite = TRUE` (both sources of `.lb_mm_source()`) fits the
## check on the draws with a finite post-MM log weight only. A draw
## whose log density is `-Inf` has zero weight, and the Pareto fits of
## the check return NA when one input is `-Inf`. When draws are dropped,
## the chain layout is lost, so the check uses one chain. With all
## weights finite, `TRUE` and `FALSE` give the same check.
#' @noRd
.lb_mm_run_loo <- function(x, psis_loo, upars, ll_fold, log_prob_fun,
                           ll_upars_fun, cfg, n_chains, gate_finite = FALSE) {
  ll_fold <- as.numeric(ll_fold)
  seen <- list(ll_fold)
  mm <- .lb_loo_moment_match(
    x = x,
    loo = psis_loo,
    post_draws = function(x, ...) upars,
    log_lik_i = function(x, i, ...) ll_fold,
    unconstrain_pars = function(x, pars, ...) upars,
    log_prob_upars = function(x, upars, ...) as.numeric(log_prob_fun(upars)),
    log_lik_i_upars = function(x, upars, i, ...) {
      ll <- as.numeric(ll_upars_fun(upars))
      seen[[length(seen) + 1L]] <<- ll
      ll
    },
    max_iters = as.integer(cfg$max_iters),
    k_threshold = cfg$k_threshold,
    split = isTRUE(cfg$split),
    cov = isTRUE(cfg$cov),
    tail_reff = cfg$tail_reff %||% "one")
  lw_post <- .lb_mm_log_weights(mm, 1L)
  ll_post <- .lb_mm_select_loglik(seen, lw_post,
                                  as.numeric(mm$pointwise[1L, "elpd_loo"]))
  split_done <- isTRUE(attr(mm, "lb_split_done")[1L])
  gate <- .lb_mm_post_gate(lw_post, ll_post, n_chains, gate_finite,
                           split = split_done)
  list(mm = mm, lw_post = lw_post, ll_post = ll_post, split = split_done,
       k_w = as.numeric(mm$diagnostics$pareto_k[1L]),
       k_F = as.numeric(gate$k_F), bias_tg = as.numeric(gate$bias_tg),
       bias_tg_wlik = as.numeric(gate$bias_tg_wlik))
}

# ── Log-likelihood at perturbed unconstrained draws ────────────────────

## Stan's flat name for every element of a `$constrain_variables()`
## list: `sigma`, `b[1]`, `L[1,1]`, `L[2,1]`, ... The index order is
## column-major, which is Stan's own CSV order and the order
## `as.numeric()` produces, so the values and the names stay aligned.
#' @noRd
.lb_flatten_pars <- function(cv) {
  if (!is.list(cv) || is.null(names(cv)))
    stop(".lb_flatten_pars: expected the named list of constrain_variables()")
  parts <- lapply(names(cv), function(nm) {
    v <- cv[[nm]]
    d <- dim(v)
    if (is.null(d)) {
      if (length(v) == 1L) return(stats::setNames(as.numeric(v), nm))
      return(stats::setNames(as.numeric(v),
                             sprintf("%s[%d]", nm, seq_along(v))))
    }
    if (length(d) == 1L)
      return(stats::setNames(as.numeric(v),
                             sprintf("%s[%d]", nm, seq_len(d))))
    idx <- expand.grid(lapply(d, seq_len))          # first index fastest
    stats::setNames(as.numeric(v),
                    sprintf("%s[%s]", nm,
                            apply(idx, 1L, paste, collapse = ",")))
  })
  unlist(parts, use.names = TRUE)
}

## Constrained draws matrix from unconstrained rows. `constrain_variables()`
## is one C++ call per draw and is the slow step of the whole method;
## it runs only on the folds where MM fires.
#' @noRd
.lb_constrain_draws <- function(fit, upars) {
  upars <- as.matrix(upars)
  rows <- lapply(seq_len(nrow(upars)), function(s)
    .lb_flatten_pars(fit$constrain_variables(
      unconstrained_variables = as.numeric(upars[s, ]))))
  out <- do.call(rbind, rows)
  dimnames(out) <- list(NULL, colnames(out))
  out
}

## The `parameters`-block columns of constrained rows, as a draws matrix
## with Stan's own column names, for `generate_quantities(fitted_params =
## )`. `.lb_flatten_pars()` names a length-1 vector `b`; Stan names it
## `b[1]`, and CmdStan's standalone generated quantities refuse a header
## that does not match the model ("Mismatch between model and
## fitted_parameters csv file"). The names come from the fit's own
## variable list, parameter by parameter and in order; both orders are
## column-major. A size difference stops with an error.
#' @noRd
.lb_gq_fitted_params <- function(fit, con, pars) {
  base <- sub("\\[.*$", "", colnames(con))
  keep <- base %in% pars
  if (!any(keep))
    stop(sprintf(paste0(".lb_gq_fitted_params: none of the constrained names ",
                        "match the parameters block (%s)"),
                 paste(pars, collapse = ", ")))
  out <- con[, keep, drop = FALSE]
  base <- base[keep]
  stan_names <- fit$metadata()$variables
  stan_base <- sub("\\[.*$", "", stan_names)
  for (p in unique(base)) {
    i <- which(base == p)
    e <- stan_names[stan_base == p]
    if (length(i) != length(e))
      stop(sprintf(paste0(".lb_gq_fitted_params: parameter %s has %d ",
                          "constrained columns, the fit has %d"),
                   p, length(i), length(e)))
    colnames(out)[i] <- e
  }
  posterior::as_draws_matrix(out)
}

## `function(upars) -> length-S log p(y_fold | theta(upars))`, summed
## over the fold's observations (one observation for LOO, the group for
## LOGO; the same sum that `log_lik_fold()` makes).
##
## The adapter defines this function. `log_lik_upars(bundle, obs_idx)` is
## a member of the adapter interface (`R/adapter.R` §"The interface"), and
## both classes provide it: `adapter_brms()` reconstructs the log-likelihood per
## family (`R/adapter_brms.R`, `.lb_constrain_draws()` plus
## [brms_log_lik_matrix()]) and `adapter_stan()` re-runs the program's
## own `log_lik` through `generate_quantities()` on the constrained
## draws. The `stan` cells need that route: their `log_lik` is a
## generated quantity, so it cannot be re-evaluated in R at perturbed
## draws.
##
## This module therefore requires the member. A fallback would be wrong:
## it would silently build the conditional brms log-likelihood for a cell
## whose adapter computes something else on purpose.
#' @noRd
.lb_log_lik_upars_fun <- function(ad, spec, full, obs) {
  if (!is.function(ad$log_lik_upars))
    stop(sprintf(paste0("est_psis_mm(%s): the adapter has no ",
                        "log_lik_upars(bundle, obs_idx) member, so the ",
                        "log-likelihood cannot be evaluated at perturbed ",
                        "unconstrained draws and moment matching cannot run. ",
                        "adapter_brms() and adapter_stan() both provide it; ",
                        "a bare adapter_base() does not (R/adapter.R ",
                        "\"The interface\")."),
                 spec$id %||% "?"))
  ad$log_lik_upars(full, obs)
}

# ── Boundary draws (integrated source) ─────────────────────────────────

## The log density at unconstrained rows, one row per call, with a Stan
## domain exception mapped to `-Inf`. Stan reports a domain error as an
## error whose message contains "Exception" (for example
## "Exception: lkj_corr_cholesky_lpdf: Random variable[2] is 0, but must
## be positive!"). Any other error propagates. The attribute `n_inf` is
## the count of rows mapped to `-Inf`.
#' @noRd
.lb_log_density_mm <- function(ad, bundle, upars) {
  upars <- as.matrix(upars)
  n_inf <- 0L
  lp <- vapply(seq_len(nrow(upars)), function(s) {
    tryCatch(as.numeric(ad$log_density(bundle, upars[s, , drop = FALSE]))[1L],
             error = function(e) {
               if (!grepl("Exception", conditionMessage(e), fixed = TRUE))
                 stop(e)
               n_inf <<- n_inf + 1L
               -Inf
             })
  }, numeric(1))
  attr(lp, "n_inf") <- n_inf
  lp
}

## The two closures of the integrated source, which share one `-Inf`
## mask.
##
## loo evaluates `log_prob_upars` and then `log_lik_i_upars` on the same
## matrix. The split step evaluates `log_prob_upars` on two matrices
## before it evaluates `log_lik_i_upars` on the first, so the cache keeps
## the last four (matrix, mask) pairs and compares with `identical()`.
## A matrix that is not in the cache gets its mask from a new
## log-density evaluation, which does not add to the count.
##
## `ll_at(upars, mask)` is the log-likelihood at unconstrained rows
## ([integrated_log_lik_upars()]). Returns
## `list(log_prob, ll_upars, n_inf)`; `n_inf()` is the count of rows that
## `log_prob` mapped to `-Inf` in all its calls.
#' @noRd
.lb_mm_int_closures <- function(ad, bundle, ll_at, n_cache = 4L) {
  st <- new.env(parent = emptyenv())
  st$cache <- list()
  st$n_inf <- 0L
  remember <- function(u, ok) {
    st$cache <- c(list(list(u = u, ok = ok)), st$cache)
    st$cache <- st$cache[seq_len(min(length(st$cache), n_cache))]
  }
  lookup <- function(u) {
    for (e in st$cache) if (identical(e$u, u)) return(e$ok)
    NULL
  }
  log_prob <- function(u) {
    lp <- .lb_log_density_mm(ad, bundle, u)
    st$n_inf <- st$n_inf + attr(lp, "n_inf")
    remember(u, is.finite(lp))
    as.numeric(lp)
  }
  ## loo wraps each MM iteration step in `try()`: an error in a closure
  ## only rejects that step. MM then ends with no transformation and
  ## reports the PSIS values as if it had run. The closures therefore
  ## record every error (count and first message) before they re-raise
  ## it; the fold run treats a recorded error as a failed MM.
  st$n_err <- 0L
  st$first_err <- NA_character_
  record <- function(e) {
    st$n_err <- st$n_err + 1L
    if (is.na(st$first_err)) st$first_err <- conditionMessage(e)
    stop(e)
  }
  ll_upars <- function(u) {
    tryCatch({
      ok <- lookup(u)
      if (is.null(ok)) {
        ok <- is.finite(.lb_log_density_mm(ad, bundle, u))
        remember(u, ok)
      }
      as.numeric(ll_at(u, mask = ok))
    }, error = record)
  }
  log_prob_rec <- function(u) tryCatch(log_prob(u), error = record)
  list(log_prob = log_prob_rec, ll_upars = ll_upars,
       n_inf = function() st$n_inf,
       n_err = function() st$n_err,
       first_err = function() st$first_err)
}

## The three inputs of one fold run, chosen by `source`.
##
##   log_lik    the fold log-likelihood at the original draws (length S)
##   closures   a function that returns `list(log_prob, ll_upars, n_inf)`.
##              It runs only on a fold where MM fires, after the fit
##              check, because it can compile a program or read the
##              adapter's `log_lik_upars` member.
##   restart    TRUE (source `isc` only): MM starts from the closure at
##              the original rows, not from `log_lik`
##              ([.lb_mm_fold_run()]).
#' @noRd
.lb_mm_source <- function(ad, spec, full, fold, memo, who, source, mode) {
  if (identical(source, "conditional")) {
    f <- .lb_fold_log_lik(ad, spec, full, fold, memo, who = who)
    ## The closures of the integrated source: the log density maps a
    ## Stan domain exception to `-Inf` (an MM step can move a draw onto
    ## a constraint boundary), the log-likelihood skips the draws of
    ## that mask (0, zero weight), and a closure error is recorded, so
    ## the fold reports a failed MM and not a step that loo rejected in
    ## silence. The check after MM uses the draws with a finite weight
    ## (`gate_finite`).
    return(list(
      log_lik = f$log_lik,
      gate_finite = TRUE,
      closures = function() {
        ll_fun <- .lb_log_lik_upars_fun(ad, spec, full, f$obs)
        .lb_mm_int_closures(ad, full, function(u, mask = NULL) {
          u <- as.matrix(u)
          if (is.null(mask)) return(as.numeric(ll_fun(u)))
          v <- numeric(nrow(u))
          if (any(mask))
            v[mask] <- as.numeric(ll_fun(u[mask, , drop = FALSE]))
          v
        })
      }))
  }
  if (identical(source, "isc")) {
    ## The corrected matrix of `psis_int_la_isc` with the registry ISC
    ## configuration, under the memo key of that configuration
    ## ([.lb_isc_full_key()]) and with the seed of the full fit. Without a
    ## sweep override of the ISC configuration, the pre-MM values of a
    ## fold are those of `psis_int_la_isc` on the same fit.
    cfg_isc <- .lb_isc_config(list())
    m <- .lb_isc_gq_bundle(ad, spec, full, cfg_isc, memo,
                           .lb_isc_full_key(cfg_isc), NULL, who = who,
                           bundle_kind = "full fit")
    f <- as.integer(fold)
    if (is.na(f) || f < 1L || f > ncol(m))
      stop(sprintf("%s(%s): fold %s outside 1:%d", who, spec$id,
                   format(fold), ncol(m)))
    ll <- as.numeric(m[, f])
    fin <- ll[is.finite(ll)]
    return(list(
      log_lik = ll,
      shift = if (length(fin)) max(fin) else 0,
      gate_finite = TRUE,
      restart = TRUE,
      closures = function() .lb_mm_int_closures(
        ad, full, isc_log_lik_upars(ad, spec, full, f, cfg_isc))))
  }
  if (!identical(source, "integrated"))
    stop(sprintf("%s(%s): unknown moment-matching source \"%s\"", who,
                 spec$id, format(source)))
  ll <- integrated_log_lik(ad, spec, full, fold, mode = mode, memo = memo,
                           role = "int")
  ## `shift`: a group log-likelihood is a sum over the group's observations and
  ## is often far below -745, where `exp()` underflows to 0. loo computes
  ## the MM MCSE with `relative_eff(exp(log_lik))`, which is then NA. The
  ## fold run moves the log-likelihood by this constant before MM and adds it
  ## back to the elpd; the weights, the Pareto-k and the MCSE do not
  ## change under the shift. The `isc` source uses the same shift.
  fin <- ll[is.finite(ll)]
  list(
    log_lik = ll,
    shift = if (length(fin)) max(fin) else 0,
    gate_finite = TRUE,
    closures = function() .lb_mm_int_closures(
      ad, full, integrated_log_lik_upars(ad, spec, full, fold, mode = mode,
                                         role = "int")))
}

# ── One fold's moment-matching run ─────────────────────────────────────

## Returns
##   status "not_fired" | "fired" | "failed"
##   base   list(elpd, mcse, mcse_loopkg, k, infl)  pre-MM PSIS values of
##                                         this fold
##   mm     list(elpd, mcse, mcse_loopkg, infl, split)  post-MM values,
##                                         NULL unless "fired"
##          `infl` is the influence series of the estimate (length S,
##          NULL when it is not available) and `split` is TRUE after the
##          split step; [.lb_mm_ij_terms()] reads both
##   k_w, k_F                    post-MM diagnostics, NA unless "fired"
##   bias_tg                     truncated-GPD Jensen term of the post-MM
##                               summand, divided by the influence r_eff;
##                               NA unless "fired"
##   bias_tg_wlik                the same term divided by `ESS(w lik) / S`
##   n_lp_inf                    log-density evaluations mapped to `-Inf`
##                               (one draw can count in several steps); 0 for
##                               a fold where MM does not fire
##
## Memoized per (source, mode, fold, MM configuration): the run is the
## expensive part. The conditional key is
## `psis_mm_fold<f>_...`; the integrated key is
## `psis_mm_int_<mode>_fold<f>_...`, with the mode resolved by
## [integration_resolve()]. The `isc` key is
## `psis_mm_int_la_isc_fold<f>_...`. So a conditional and an integrated
## run never share a memo entry, and two modes never share one.
#' @noRd
.lb_mm_fold <- function(ad, spec, full, fold, cfg, sampling, memo,
                        who = "est_psis_mm", source = "conditional",
                        mode = NULL) {
  tag <- "psis_mm"
  if (identical(source, "integrated")) {
    mode <- integration_resolve(spec, mode, "int")$mode
    tag <- sprintf("psis_mm_int_%s", mode)
  }
  if (identical(source, "isc")) tag <- "psis_mm_int_la_isc"
  key <- sprintf("%s_fold%s_k%.6f_i%d_s%d_c%d_t%s_ij%d", tag, format(fold),
                 cfg$k_threshold, as.integer(cfg$max_iters),
                 isTRUE(cfg$split), isTRUE(cfg$cov), cfg$tail_reff %||% "one",
                 isTRUE(cfg$ij_mcse))
  memo_get(memo, key,
           function() .lb_mm_fold_run(ad, spec, full, fold, cfg, sampling,
                                      memo, who, source, mode))
}

#' @noRd
.lb_mm_fold_run <- function(ad, spec, full, fold, cfg, sampling, memo, who,
                            source = "conditional", mode = NULL) {
  spec <- resolve_model(spec)
  src <- .lb_mm_source(ad, spec, full, fold, memo, who, source, mode)
  ll_fold <- src$log_lik
  n_chains <- .lb_n_chains(sampling, full)
  psis <- psis_elpd_fold(ll_fold, n_chains = n_chains)
  base <- list(elpd = as.numeric(psis$elpd), mcse = as.numeric(psis$mcse),
               mcse_loopkg = as.numeric(psis$mcse_loopkg), k = as.numeric(psis$k))
  ## The PSIS influence series of the fold, for the cell-total IJ MCSE
  ## ([.lb_mm_ij_terms()]). The weights are those of `elpd`. Only with
  ## `ij_mcse`: the ESS inside `.lb_infl_mcse()` costs time on every fold.
  lw_base <- if (isTRUE(cfg$ij_mcse)) .lb_psis_fold_log_weights(psis)
  base$infl <- if (is.null(lw_base)) NULL
    else .lb_infl_mcse(ll_fold, n_chains = n_chains, log_w = lw_base,
                       keep_infl = TRUE)$infl
  out <- list(status = "not_fired", base = base, mm = NULL,
              k_w = NA_real_, k_F = NA_real_, bias_tg = NA_real_,
              bias_tg_wlik = NA_real_,
              n_lp_inf = 0L)
  if (!.lb_mm_fired(base$k, cfg$k_threshold)) return(out)

  if (is.null(full$fit))
    stop(sprintf(paste0("%s(%s): fold %s needs moment matching ",
                        "(k_psis = %.3f > %.2f), and moment matching needs ",
                        "the CmdStanMCMC object. bundle$fit is NULL, so the ",
                        "unconstrained draws and log_prob() are unavailable. ",
                        "A draws-only bundle can run psis, not psis_mm."),
                 who, spec$id, format(fold), base$k, cfg$k_threshold))
  ## Outside the catch below: a loo without the helpers of the MM copy
  ## stops the task instead of giving a silent PSIS passthrough.
  .lb_loo_mm_check()

  upars <- ad$unconstrain(full)
  cl <- src$closures()
  ## The integrated source shifts the log-likelihood for MM (see
  ## `.lb_mm_source()`); the conditional source has no shift and passes
  ## its closure unchanged.
  shift <- as.numeric(src$shift %||% 0)
  ll_upars_mm <- if (identical(shift, 0)) cl$ll_upars else
    function(u) cl$ll_upars(u) - shift
  ## `restart` (source `isc`): the closure draws other inner random
  ## numbers than the pass that gave `ll_fold`. MM therefore starts from
  ## the closure at the original rows, so that the k comparisons inside
  ## MM use one random-number stream. The psis object is built on the
  ## shifted values, so that its elpd is on the scale of the MM steps
  ## also when the start k is at or below the threshold and MM makes no
  ## step.
  psis_loo <- psis$psis_loo
  ll_start <- ll_fold
  if (isTRUE(src$restart)) {
    err <- NULL
    p0 <- tryCatch({
      ll_start <- as.numeric(cl$ll_upars(upars))
      psis_elpd_fold(ll_start - shift, n_chains = n_chains)
    }, error = function(e) {
      err <<- conditionMessage(e)
      NULL
    })
    if (is.null(p0)) {
      lb_log("%s(%s) fold %s: the start values of moment matching failed: %s",
             who, spec$id, format(fold), err)
      out$n_lp_inf <- as.integer(cl$n_inf())
      out$status <- "failed"
      return(out)
    }
    psis_loo <- p0$psis_loo
    if (!.lb_mm_fired(p0$k, cfg$k_threshold))
      lb_log(paste0("%s(%s) fold %s: k = %.3f at the start values of moment ",
                    "matching (%.3f before); MM makes no step"),
             who, spec$id, format(fold), p0$k, base$k)
  }
  run <- tryCatch(
    .lb_mm_run_loo(x = full$fit, psis_loo = psis_loo, upars = upars,
                   ll_fold = ll_start - shift,
                   log_prob_fun = cl$log_prob,
                   ll_upars_fun = ll_upars_mm, cfg = cfg, n_chains = n_chains,
                   gate_finite = src$gate_finite),
    error = function(e) {
      lb_log("%s(%s) fold %s: moment matching failed: %s", who, spec$id,
             format(fold), conditionMessage(e))
      NULL
    })
  out$n_lp_inf <- as.integer(cl$n_inf())
  ## `psis_mm` has no `n_lp_inf` column, so the count goes to the log.
  if (identical(source, "conditional") && out$n_lp_inf > 0L)
    lb_log("%s(%s) fold %s: %d log-density evaluation(s) mapped to -Inf in MM",
           who, spec$id, format(fold), out$n_lp_inf)
  ## An error inside the closures means that MM did not run: loo
  ## rejected the failing steps and kept the PSIS values. Report it as a
  ## failed MM, not as an MM result. Both sources record their errors.
  if (!is.null(run) && isTRUE(cl$n_err() > 0L)) {
    lb_log(paste0("%s(%s) fold %s: %d error(s) in the moment-matching ",
                  "closures (first: %s); reported as a failed MM"),
           who, spec$id, format(fold), as.integer(cl$n_err()),
           cl$first_err())
    run <- NULL
  }
  ## A failed MM is a per-fold passthrough to PSIS with applied = FALSE,
  ## not an NA row: the composite then selects PSIS.
  if (is.null(run)) {
    out$status <- "failed"
    return(out)
  }
  if (is.null(run$ll_post))
    lb_log(paste0("%s(%s) fold %s: no recorded log-lik pairs with the ",
                  "post-MM weights; k_F is NA and the guard reads k_w"),
           who, spec$id, format(fold))
  mm <- run$mm
  out$status <- "fired"
  out$k_w <- run$k_w
  out$k_F <- run$k_F
  out$bias_tg <- run$bias_tg
  out$bias_tg_wlik <- run$bias_tg_wlik
  ## `mcse` is the delta form of the influence series of the post-MM
  ## weights and the paired log-likelihood (`.lb_infl_mcse()`), the
  ## convention of the pre-MM `mcse`. After the split step, the variance
  ## is the sum over the two halves ([.lb_split_infl_var()]). The shift
  ## does not change it. It is NA when no log-likelihood pairs with the
  ## weights.
  ## `mcse_loopkg` is loo's value as returned: loo already corrects it with
  ## its own r_eff of the fold (`mcse_elpd(..., r_eff = r_eff_i)` inside
  ## `loo_moment_match_i`).
  infl_post <- if (is.null(run$ll_post)) NULL
    else .lb_infl_mcse(run$ll_post, n_chains = n_chains,
                       log_w = run$lw_post, split = isTRUE(run$split),
                       keep_infl = TRUE)
  out$mm <- list(
    elpd = as.numeric(mm$pointwise[1L, "elpd_loo"]) + shift,
    mcse = as.numeric(infl_post$mcse %||% NA_real_),
    mcse_loopkg = as.numeric(mm$pointwise[1L, "mcse_elpd_loo"]),
    infl = infl_post$infl, split = isTRUE(run$split))
  out
}

## The per-fold IJ terms of a moment-matching fold run, in the form of
## [.lb_ij_fold_terms()]: `L2` is the influence series of the reported
## estimate, `l1ss = 0` (no refit side), and `split` is TRUE when the
## series comes from the split step of MM. Row `s` of the series belongs
## to draw `s` of the full fit: with the split step, rows 1..S/2 are the
## transformed draws `T(theta_s)` and the other rows are `theta_s`. The
## influence treats the transformation as fixed. NULL when the reported
## estimate has no influence series (MM ran and no log-likelihood pairs
## with the post-MM weights); the rep then has no IJ total.
#' @noRd
.lb_mm_ij_terms <- function(r) {
  use <- if (identical(r$status, "fired")) r$mm else r$base
  infl <- use$infl
  if (is.null(infl) || !length(infl) || !all(is.finite(infl))) return(NULL)
  list(L2 = as.numeric(infl), l1ss = 0, split = isTRUE(use$split))
}

## The reported diagnostic: the post-MM composite when MM ran, the
## pre-MM k_psis when it did not.
#' @noRd
.lb_mm_reported_k <- function(r) {
  if (identical(r$status, "fired")) .lb_mm_kmax(r$k_w, r$k_F) else r$base$k
}

# ── Estimators ─────────────────────────────────────────────────────────

## PSIS with moment matching of the fold proposal. MM is reported
## whenever it fired; there is no post-MM check.
##
## `config$ij_mcse = TRUE` attaches the per-fold IJ terms
## ([.lb_mm_ij_terms()]) as the `"ij_terms"` attribute, as
## [est_cvbridge()] does. The rep-level step sums the influence series
## over all folds per draw, so the total keeps the covariance between
## folds that the RSS of the fold MCSEs leaves out. The method then needs
## every fold of the rep in one task ([.lb_needs_all_folds()]).
#' @noRd
est_psis_mm <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  cfg <- .lb_mm_config(config)
  r <- .lb_mm_fold(ad, spec, full, fold, cfg, sampling, memo,
                   who = "est_psis_mm")
  applied <- identical(r$status, "fired")
  use <- if (applied) r$mm else r$base
  out <- .lb_assert_columns(list(
    elpd_psis_mm = as.numeric(use$elpd),
    mcse_psis_mm = as.numeric(use$mcse),
    mcse_psis_mm_loopkg = as.numeric(use$mcse_loopkg %||% NA_real_),
    k_psis_mm = .lb_mm_reported_k(r),
    k_w_psis_mm = as.numeric(r$k_w),
    k_F_psis_mm = as.numeric(r$k_F),
    bias_jensen_truncgpd_psis_mm = as.numeric(r$bias_tg %||% NA_real_),
    bias_jensen_truncgpd_psis_mm_wlik = as.numeric(r$bias_tg_wlik %||% NA_real_),
    mm_psis_mm_applied = applied), "psis_mm")
  if (isTRUE(cfg$ij_mcse))
    attr(out, "ij_terms") <- list(psis_mm = .lb_mm_ij_terms(r))
  out
}

# ── Integrated estimators: psis_mm_int_<mode> ─────────────────────────

## `psis_mm` on the integrated fold log-likelihood. The semantics are
## those of [est_psis_mm()]: MM is reported whenever it fired, there is
## no post-MM check, a failed MM passes through to the plain integrated
## PSIS value with `applied = FALSE`, and the MCSE pair is that of
## `psis_mm` (`mcse_<id>`, `mcse_<id>_loopkg`). `config$mode` selects the
## integration mode; the default is
## the mode in the method id.
##
## `config$ij_mcse = TRUE` attaches the per-fold IJ terms of the reported
## estimate ([.lb_mm_ij_terms()]), keyed by the method id, as in
## [est_psis_mm()]. The series is on the fold log-likelihood of the
## source; the shift of the MM steps does not change it.
#' @noRd
.lb_est_mm_int <- function(ad, spec, full, fold, config, sampling, memo,
                           mode, id, source = "integrated") {
  .lb_int_require_fit(full, spec, id,
                      if (identical(source, "isc"))
                        "the split-RQMC ISC generated-quantities pass"
                      else "the integrate-loo generated-quantities pass")
  cfg <- .lb_mm_config(config)
  mode <- (config %||% list())$mode %||% mode
  r <- .lb_mm_fold(ad, spec, full, fold, cfg, sampling, memo,
                   who = sprintf("est_%s", id), source = source,
                   mode = mode)
  applied <- identical(r$status, "fired")
  use <- if (applied) r$mm else r$base
  out <- list(as.numeric(use$elpd), as.numeric(use$mcse),
              as.numeric(use$mcse_loopkg %||% NA_real_),
              .lb_mm_reported_k(r), as.numeric(r$k_w), as.numeric(r$k_F),
              as.numeric(r$bias_tg %||% NA_real_),
              as.numeric(r$bias_tg_wlik %||% NA_real_), applied,
              as.integer(r$n_lp_inf %||% 0L))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "mcse_%s_loopkg", "k_%s",
                          "k_w_%s", "k_F_%s",
                          "bias_jensen_truncgpd_%s",
                          "bias_jensen_truncgpd_%s_wlik", "mm_%s_applied",
                          "n_lp_inf_%s"), id)
  out <- .lb_assert_columns(out, id)
  if (isTRUE(cfg$ij_mcse))
    attr(out, "ij_terms") <- stats::setNames(list(.lb_mm_ij_terms(r)), id)
  out
}

#' @noRd
est_psis_mm_int_an <- function(ad, spec, full, fold, config, rep_id,
                               sampling, memo)
  .lb_est_mm_int(ad, spec, full, fold, config, sampling, memo, "an",
                 "psis_mm_int_an")

#' @noRd
est_psis_mm_int_qu <- function(ad, spec, full, fold, config, rep_id,
                               sampling, memo)
  .lb_est_mm_int(ad, spec, full, fold, config, sampling, memo, "qu",
                 "psis_mm_int_qu")

#' @noRd
est_psis_mm_int_la <- function(ad, spec, full, fold, config, rep_id,
                               sampling, memo)
  .lb_est_mm_int(ad, spec, full, fold, config, sampling, memo, "la",
                 "psis_mm_int_la")

## `psis_mm` on the corrected fold log-likelihood of `psis_int_la_isc`
## (source `isc`). The pre-MM values and the non-fired folds are those of
## `psis_int_la_isc` on the same fit. At the moment-matched rows, the
## log-likelihood is the ISC shell at the constrained rows
## ([isc_log_lik_upars()]). The ISC configuration is the registry
## configuration of `psis_int_la_isc`; `config` holds the MM fields only.
#' @noRd
est_psis_mm_int_la_isc <- function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo) {
  spec <- resolve_model(spec)
  who <- "est_psis_mm_int_la_isc"
  ## An ISC field in `config` would have no effect: the ISC
  ## configuration is the registry configuration of `psis_int_la_isc`.
  ## `split` is an MM field here.
  isc_fields <- c(setdiff(names(.LB_ISC_METHOD_CONFIG), c("mode", "split")),
                  "isc_group", "draws")
  bad <- intersect(names(config %||% list()), isc_fields)
  if (length(bad))
    stop(sprintf(paste0("%s(%s): config$%s is an ISC field. This method uses ",
                        "the ISC configuration of psis_int_la_isc; its config ",
                        "holds the moment-matching fields only."),
                 who, spec$id, bad[[1L]]))
  .lb_isc_require_engine(.lb_isc_config(list()), spec, who)
  path <- isc_stan_file(spec)
  ## Without the group selector, each MM call would correct every group
  ## on every row, which is one full ISC pass per MM step.
  if (!("isc_group" %in% stan_data_vars(path)))
    stop(sprintf(paste0("%s(%s): %s does not declare isc_group, so each ",
                        "moment-matching step would correct every group. Port ",
                        "the selector into the shell, or run this cell with ",
                        "psis_int_la_isc only."),
                 who, spec$id, basename(path)))
  .lb_est_mm_int(ad, spec, full, fold, config, sampling, memo, "la",
                 "psis_mm_int_la_isc", source = "isc")
}

