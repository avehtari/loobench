## est_integrated.R --- the integrated-marginal estimators:
## `psis_int_{an,la,qu}`, `psis_marg`, `mlbridge_marg` and `cvbridge_marg`.
##
## What "integrated" means: the fold elpd is
## `log p(y_g | y_-g) = log int p(y_g | theta, b_g) p(b_g | theta) db_g`,
## with the group-level parameter `b_g` marginalized. Stan does the
## marginalization: analytically (`an`), by `integrate_1d` (`qu`) or by
## the embedded Laplace approximation (`la`). PSIS still reweights the
## global parameters (Vehtari et al. 2017, 2024).
## `R/adapter_integrated.R` contains the Stan side; this file contains
## the estimator side.
##
## ── THE METHODS ──────────────────────────────────────────────────────
##
## `psis_int_<mode>`  PSIS on the integrated log-likelihood of the
##                    cell's integrate-loo program: on a LOGO cell the
##                    group log-likelihood `log_lik_g[_qu|_la]`, on a
##                    LOO cell the per-observation `log_lik`. The mode
##                    is part of the method id, so the column names
##                    contain it.
## `psis_marg`        PSIS-LOO on the `log_lik` of
##                    `poisson_vi_integrate.stan` (roaches).
## `mlbridge_marg`      marginal model: the log marginal likelihood of the
##                    full marginal fit minus that of the fit without
##                    group g. Each one is a bridge-sampling estimate
##                    against a fitted normal proposal (Meng and Wong
##                    1996; Gronau et al. 2017).
## `cvbridge_marg`       the Meng-Wong bridge directly between the full and
##                    the leave-group-out marginal posteriors
##                    (`R/est_bridge.R`).
##
## ── ONE DIAGNOSTIC CONVENTION ────────────────────────────────────────
##
## `psis_int_an`, `psis_int_la`, `psis_int_qu` and `psis_marg`
## route through [psis_elpd_fold()] (`R/diagnostics.R`), as `est_psis.R`
## does. That means:
##
##   * PSIS with `r_eff = 1`, so the tail length is `ps_tail_length(S, 1)`
##     and `k_<id>` is on the package convention (`r_eff = 1`, right
##     tail), so the values are comparable across methods;
##   * the MCSE `mcse_<id>` is the delta form of the influence series of
##     the PSIS weights, with the `r_eff` of that series. The
##     `mcse_<id>_loopkg` variant is the `r_eff = 1` loo Eq. 6 plug-in,
##     corrected afterwards for the per-obs ESS of the likelihood with
##     [reff_correct_mcse()]. Without an `r_eff` correction the
##     integrated-PSIS MCSE understates the cross-rep SD about 2 times.
##
## The alternative, an ESS-based `r_eff` passed into `loo::loo()`, sets
## the PSIS tail length `M = ps_tail_length(S, r_eff)`, so it changes
## `elpd` and `k` as well as the MCSE. `.lb_int_reff()` below defines
## that alternative; no estimator uses it.
##
## ── NOT IN THIS FILE ─────────────────────────────────────────────────
##
## `psis_int_la_isc` (the split-RQMC correction of the Laplace marginal)
## is `R/est_isc.R`. The Laplace mode-find and Hessian it builds on are
## here, because they also document what mode `la` computes; the ISC
## weights, the QMC lattice and the Jensen correction are not.
## Integrated brute force and integrated MixIS are in
## `R/est_integrated_cv.R`.

# ── The shared post-GQ recipe ──────────────────────────────────────────

## ESS-based relative efficiency of the integrated likelihood:
## `loo::relative_eff(exp(ll), chain_id)`, and `NULL` when the chain
## count does not divide the draw count. `NULL` makes `loo::loo()` fall
## back to `r_eff = 1`.
##
## The exponential is taken on the raw log-likelihood. It is scale-sensitive;
## `relative_eff()` is not, so a column that overflows to `Inf` yields
## `NA` there and `loo` then uses 1 for that column.
##
## No estimator in this file calls it (see the file header). It stays as
## the definition of the alternative convention, which a test checks.
#' @noRd
.lb_int_reff <- function(ll, n_chains) {
  s <- nrow(ll)
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (is.na(n_ch) || n_ch < 1L || (s %% n_ch) != 0L) return(NULL)
  tryCatch(loo::relative_eff(exp(ll),
                             chain_id = rep(seq_len(n_ch), each = s %/% n_ch)),
           error = function(e) NULL)
}

## The integrated PSIS estimate of one fold, on the `est_psis.R`
## convention (see the file header). This is one call to
## [psis_elpd_fold()] and nothing else. The package has one PSIS
## implementation (two copies can become different), and the integrated
## family uses it too.
##
## PSIS is independent per fold, so the per-fold call gives the same
## numbers as a whole-matrix call on the same convention.
##
## `r_eff` is the influence-series ESS ratio of `mcse`, and `r_eff_lik`
## the per-obs likelihood ESS ratio of `mcse_loopkg` ([reff_per_obs()]).
## Both are finite scalars in `[1e-3, 1]`. Neither is a
## `relative_eff()` value passed into `loo::loo()`, and neither is `NA`
## for a finite input.
#' @noRd
.lb_int_psis_fold <- function(log_lik_vec, n_chains = 1L) {
  d <- psis_elpd_fold(log_lik_vec, n_chains = n_chains)
  list(elpd = as.numeric(d$elpd),
       mcse = as.numeric(d$mcse),
       mcse_loopkg = as.numeric(d$mcse_loopkg),
       k = as.numeric(d$k),
       mcse_reff1 = as.numeric(d$mcse_reff1),
       r_eff = as.numeric(d$r_eff),
       r_eff_lik = as.numeric(d$r_eff_lik),
       psis_loo = d$psis_loo)
}

## The columns of one integrated method: the four per-fold ones
## (`elpd_<id>`, `mcse_<id>`, `mcse_<id>_loopkg`, `k_<id>`), plus
## the cell-total IJ MCSE `mcse_<id>_ij` when the method declares it
## (`psis_int_{an,la,qu}`). `psis_marg` does not: it is the roaches
## reference and is not a member of the PSIS family that reports the
## cell-total IJ (see `R/est_psis.R`).
##
## `bias_jensen_truncgpd_<id>`: the truncGPD Jensen bias predictor of the
## integrated column, [psis_truncgpd_bias()].
#' @noRd
.lb_int_psis_columns <- function(log_lik_vec, n_chains, id, ij_mcse = NULL) {
  d <- .lb_int_psis_fold(log_lik_vec, n_chains)
  out <- list(d$elpd, d$mcse, d$mcse_loopkg, d$k)
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "mcse_%s_loopkg", "k_%s"), id)
  if (!is.null(ij_mcse))
    out[[sprintf("mcse_%s_ij", id)]] <- as.numeric(ij_mcse)
  out[[sprintf("bias_jensen_truncgpd_%s", id)]] <-
    psis_truncgpd_bias(log_lik_vec, n_chains,
                       log_weights = .lb_psis_fold_log_weights(d))
  .lb_assert_columns(out, id)
}

## The full S x n_folds integrated matrix, for the cell-total IJ.
##
## [integrated_log_lik()] returns one fold's vector but memoizes the
## whole matrix under `integrated_log_lik_<mode>`
## (`R/adapter_integrated.R`). This function reads that entry through the
## same key and the same resolution. So the IJ runs on the same matrix
## that the per-fold calls slice, and the GQ pass runs only once.
#' @noRd
.lb_int_full_matrix <- function(ad, spec, full, mode, memo, seed = NULL) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, mode, "int")
  memo_get(memo, sprintf("integrated_log_lik_%s", res$mode),
           function() .lb_integrated_gq(ad, spec, full, res, seed))
}

## The `mcse_<id>_ij` scalar of an integrated method.
##
## `r_eff = 1` inside `loo::loo()`, which is the convention this family
## already uses per fold (see the file header).
#' @noRd
.lb_int_ij_mcse <- function(ad, spec, full, mode, n_chains, id, memo) {
  .lb_ij_cell_mcse(.lb_int_full_matrix(ad, spec, full, mode, memo),
                   n_chains, id, memo)
}

## Every integrated method needs CmdStan: `psis_int_*` run a
## standalone GQ pass on the full fit's draws, `psis_marg` fits its own
## program, `mlbridge_marg` and `cvbridge_marg` fit the marginal model. A
## draws-only bundle (a stripped fixture, `R/fixtures.R`) therefore
## cannot run any of them. The error names that cause here, before a
## later failure inside the compiler.
#' @noRd
.lb_int_require_fit <- function(full, spec, id, what) {
  if (!is.null(full$fit)) return(invisible(TRUE))
  stop(sprintf(paste0("est_%s(%s): the full-fit bundle has fit = NULL ",
                      "(draws-only bundle or stripped fixture), so %s ",
                      "cannot run. Every integrated method needs a live ",
                      "CmdStanMCMC and CmdStan."),
               id, resolve_model(spec)$id, what))
}

# ── psis_int_an / _la / _qu (LOO and LOGO cells) ────────────────────────

## On a LOO cell the integrate-loo program emits
## `log_lik[i] = log p(y_i | y_{g(i)\i}, theta)`, the ratio of the
## group's full and leave-one-out marginals. The group-level parameter
## of the held-out observation is not in the target, so the
## singleton-group failure of plain PSIS-LOO does not occur. On a LOGO
## cell it emits the group log-likelihood `log_lik_g[_qu|_la]`.

## One implementation, three ids. `config$mode` selects the Stan variable
## (`log_lik_g`, `log_lik_g_qu` or `log_lik_g_la`); the default is the
## mode in the method id, so a caller that passes `config = list()` still
## gets the documented method. A cell that does not support the mode
## fails in `integration_resolve()` with the modes it does support.
#' @noRd
.lb_est_psis_int <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo, mode, id) {
  .lb_int_require_fit(full, spec, id,
                      "the integrate-loo generated-quantities pass")
  mode <- (config %||% list())$mode %||% mode
  ll <- integrated_log_lik(ad, spec, full, fold, mode = mode,
                           memo = memo, role = "int")
  n_ch <- .lb_n_chains(sampling, full)
  ij <- .lb_int_ij_mcse(ad, spec, full, mode, n_ch, id, memo)
  .lb_int_psis_columns(ll, n_ch, id, ij)
}

#' @noRd
est_psis_int_an <- function(ad, spec, full, fold, config, rep_id, sampling,
                            memo)
  .lb_est_psis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                   "an", "psis_int_an")

#' @noRd
est_psis_int_la <- function(ad, spec, full, fold, config, rep_id, sampling,
                            memo)
  .lb_est_psis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                   "la", "psis_int_la")

#' @noRd
est_psis_int_qu <- function(ad, spec, full, fold, config, rep_id, sampling,
                            memo)
  .lb_est_psis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                   "qu", "psis_int_qu")

# ── psis_marg (roaches) ──────────────────────────────────────────────────

## The roaches reference. `poisson_vi_integrate.stan` is a separate
## program on a separate data source, so this method fits it instead of
## running a GQ pass on the cell's own draws ([fit_intpsis()]). The fit
## is shared by every fold of the rep through the process-level cache,
## and by every estimator of one fold through the memo.
#' @noRd
est_psis_marg <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  .lb_int_require_fit(full, spec, "psis_marg",
                      "the integrated-PSIS fit of poisson_vi_integrate.stan")
  cfg <- utils::modifyList(list(mode = "an", reltol = 1e-4),
                           config %||% list())
  b <- memo_get(memo, "intpsis_fit",
                function() fit_intpsis(ad, spec, rep_id, sampling, cfg$reltol))
  ll <- b$log_lik
  fold <- as.integer(fold)
  if (is.null(ll) || fold < 1L || fold > ncol(ll))
    stop(sprintf("est_psis_marg(%s): fold %s outside 1:%d",
                 resolve_model(spec)$id, format(fold),
                 if (is.null(ll)) 0L else ncol(ll)))
  .lb_int_psis_columns(ll[, fold], .lb_n_chains(sampling, b), "psis_marg")
}

# ── The marginal fits and their bridges (mlbridge_marg, cvbridge_marg) ──────

#' Defaults of the two `marg` integrated bridge methods
#'
#' `n_try_full` / `n_try_fold` are the retry counts: a draw at the
#' RE-correlation boundary unconstrains to `+-Inf`, and no bridge can
#' use that fit; a new seed removes the problem.
#' `mcse_gate` and `gap_wide` are the per-fold thresholds of the bridge
#' trust rule. They have the names and the values of `est_bridge.R`'s
#' `LB_BRIDGE_DEFAULTS`, so `cvbridge_marg` and `cvbridge_mmall` use
#' one definition: rescue when the plain bridge is not finite, or
#' `mcse >= 0.3`, or `cross_density_gap > 50`.
#'
#' The method `config` supplies the thresholds; `LB_BRIDGE_DEFAULTS`
#' never does. `METHOD_REGISTRY$cvbridge_marg$config` sets both to
#' `Inf`, which disables the rescue on the reference.
#'
#' The proposal draws of `mlbridge_marg` take their seeds from
#' `.lb_es_proposal_seed()` (`R/fit.R`), which gives every
#' `(rep, fold, stream, try)` its own seed. Fold `g` bridges its fold
#' fit on the `"fold"` stream and the full fit on the `"full"` stream,
#' so the full fit gets independent proposal draws in each fold. One
#' shared estimate would enter all `G` folds of a rep with the same
#' error, and its proposal error would add `G` times to the cell total.
#' `seed_step` is the seed step of a marginal-fit retry; the proposal
#' seeds do not use it.
#'
#' `proposal_fit` is the covariance of the normal proposal of
#' `mlbridge_marg`: `"sample"` (the sample covariance) or `"hybrid"`
#' (its geometric mean with the score-matching covariance from the
#' posterior gradients; `R/bridge_normal.R`).
#'
#' @format A named list.
#' @export
LB_INTBRIDGE_DEFAULTS <- list(n_try_full = 3L, n_try_fold = 2L,
                              seed_step = 7777L, mm_modes = "mean",
                              mcse_gate = 0.3, gap_wide = 50,
                              proposal_fit = "sample")

## A marginal fit with a fit retry. The retry gate is "every
## unconstrained draw is finite": a draw at the RE-correlation boundary
## unconstrains to `+-Inf`, and no bridge can use such a fit. Attempt 1
## uses the default seed of [fit_marginal()], attempt `a` the seed
## `base_seed + (a - 1) * seed_step`.
#' @noRd
.lb_marginal_fit <- function(ad, spec, rep_id, sampling, fold, n_try) {
  base_seed <- seed_for(spec, rep_id, if (is.null(fold)) "full" else fold)
  what <- if (is.null(fold)) "full" else sprintf("fold%04d", fold)
  last <- NULL
  for (att in seq_len(max(1L, as.integer(n_try)))) {
    seed <- if (att == 1L) NULL
            else as.integer(base_seed + (att - 1L) * LB_INTBRIDGE_DEFAULTS$seed_step)
    b <- tryCatch({
      b <- fit_marginal(ad, spec, rep_id, sampling, fold = fold, seed = seed)
      n_bad <- sum(!is.finite(ad$unconstrain(b)))
      if (n_bad) stop(sprintf("%d non-finite unconstrained value(s)", n_bad))
      b
    }, error = function(e) {
      last <<- conditionMessage(e)
      lb_log("marginal fit %s %s attempt %d failed: %s",
             resolve_model(spec)$id, what, att, conditionMessage(e))
      NULL
    })
    if (!is.null(b)) return(b)
  }
  stop(sprintf("marginal fit (%s): %s failed after %d attempts: %s",
               resolve_model(spec)$id, what, as.integer(n_try),
               last %||% "unknown"))
}

## The full and the fold marginal fit of the two `marg` bridge methods.
## The full one is fitted once per task (memo key without a fold id);
## the fold one is in the memo until the fold is purged. `brute_marg`
## reads the fold key.
#' @noRd
.lb_marginal_fits <- function(ad, spec, rep_id, fold, sampling, memo, cfg) {
  full_b <- memo_get(memo, "marginal_fit_full",
                     function() .lb_marginal_fit(ad, spec, rep_id, sampling,
                                                 NULL, cfg$n_try_full))
  fold_b <- memo_get(memo, sprintf("marginal_fit_fold%d", as.integer(fold)),
                     function() .lb_marginal_fit(ad, spec, rep_id, sampling,
                                                 as.integer(fold),
                                                 cfg$n_try_fold))
  list(full = full_b, fold = fold_b)
}

## The log marginal likelihood of one marginal fit
## ([.lb_normal_bridge_logml()], R/bridge_normal.R), with the proposal
## seeds `seeds`. A run that is not finite is repeated with the next seed
## of `seeds`; the fit stays the same. The last result is returned, also
## when it is not finite. The caller builds `seeds` with
## [.lb_es_proposal_seed()], one seed per try.
#' @noRd
.lb_marginal_logml <- function(ad, spec, what, bundle, sampling, seeds, cfg) {
  n_ch <- .lb_n_chains(sampling, bundle)
  seeds <- as.integer(seeds)
  out <- NULL
  for (att in seq_along(seeds)) {
    seed <- seeds[att]
    out <- tryCatch(.lb_normal_bridge_logml(
                      bundle, ad, n_ch, seed,
                      proposal_fit = cfg$proposal_fit %||% "sample"),
                    error = function(e) list(logml = NA_real_,
                                             mcse_logml = NA_real_,
                                             error = conditionMessage(e)))
    if (is.finite(out$logml)) return(out)
    lb_log("marginal logml %s %s attempt %d failed: %s",
           resolve_model(spec)$id, what, att, out$error %||% "not finite")
  }
  out
}

## Integrated CV bridge sampling on the marginal model: the difference of
## the two log marginal likelihoods, each against its own fitted normal
## proposal. The fits are those of `cvbridge_marg` and `brute_marg`
## (memo keys `marginal_fit_*`). Each fold bridges the full fit on the
## `"full"` proposal-seed stream of [.lb_es_proposal_seed()], so the
## proposal errors of the full-fit estimate are independent across the
## folds of a rep and average out in the cell total. Both estimates of a
## fold are in the memo (`marginal_logml_full_fold<f>`,
## `marginal_logml_fold<f>`).
#' @noRd
est_mlbridge_marg <- function(ad, spec, full, fold, config, rep_id, sampling,
                            memo) {
  .lb_int_require_fit(full, spec, "mlbridge_marg",
                      "the pure-marginal fits of <cell>_marginal_w.stan")
  cfg <- utils::modifyList(LB_INTBRIDGE_DEFAULTS, config %||% list())
  p <- .lb_marginal_fits(ad, spec, rep_id, fold, sampling, memo, cfg)
  f <- as.integer(fold)
  ## One proposal-seed stream per bridge, one seed per try.
  prop_seeds <- function(stream, n_try)
    .lb_es_proposal_seed(spec, rep_id, f, stream,
                         seq_len(max(1L, as.integer(n_try))))
  lm_full <- memo_get(memo, sprintf("marginal_logml_full_fold%d", f),
                      function() .lb_marginal_logml(
                        ad, spec, sprintf("full (fold%04d)", f), p$full,
                        sampling, prop_seeds("full", cfg$n_try_full), cfg))
  lm_fold <- memo_get(memo, sprintf("marginal_logml_fold%d", f),
                      function() .lb_marginal_logml(
                        ad, spec, sprintf("fold%04d", f), p$fold, sampling,
                        prop_seeds("fold", cfg$n_try_fold), cfg))
  elpd <- as.numeric(lm_full$logml) - as.numeric(lm_fold$logml)
  ## The MCSEs of the two log marginal likelihoods are combined in
  ## quadrature (the two fits are independent), once for the delta form
  ## and once for the log-normal variant.
  quad <- function(field) {
    m <- c(as.numeric(lm_full[[field]] %||% NA_real_),
           as.numeric(lm_fold[[field]] %||% NA_real_))
    if (is.finite(elpd) && all(is.finite(m))) sqrt(sum(m^2)) else NA_real_
  }
  .lb_assert_columns(list(elpd_mlbridge_marg = elpd,
                          mcse_mlbridge_marg = quad("mcse_logml"),
                          mcse_mlbridge_marg_lognormal =
                            quad("mcse_logml_lognormal")),
                     "mlbridge_marg")
}

# ── cvbridge_marg: the Meng-Wong bridge between the two marginal posteriors

## THE INTERFACE TO `R/est_bridge.R`. `cvbridge_marg` is the CV bridge
## estimator applied to the marginal posteriors instead of the
## conditional ones: the same Meng-Wong iteration, the same cross-density
## gap, the same MM-mean variant. A second copy of that iteration here
## could become different from the first, so this module calls
## `est_bridge.R` directly:
##
##   .lb_cvbridge_run(full, fold_refit, ad, cfg)             plain component
##   .lb_cvbridge_mmall_run(full, fold_refit, ad, mm_mode, cfg) MM component
##   .lb_bridge_suspect(bb, cfg)                               bridge trust rule
##
## All three take bundles, not fold ids, so no refit and no memo is
## involved. A rename in `est_bridge.R` therefore stops here with an
## error and has no silent fallback.

## `cvbridge_marg`: the Meng-Wong iteration run directly between the
## draw sets of the full and the leave-group-out marginal posteriors,
## with no proposal distribution. This is the reference of
## `pupil_sigma_group` (see REFERENCES.md §4.5). `mlbridge_marg` is
## about 4x noisier on this cell (cross-rep sd 0.087 against 0.020 at
## S = 16000).
##
## Bridge trust rule. `config$mm_modes = "mean"` names the MM component
## that the method computes. The per-fold bridge trust rule decides
## whether the method reports the MM value. That rule is
## `.lb_bridge_suspect()` of `est_bridge.R` on the threshold pair
## `{mcse_gate, gap_wide}`, so `cvbridge_marg` and `cvbridge_mmall` use
## one definition (rescue when not finite, or `mcse >= mcse_gate`, or
## `gap > gap_wide`).
##
## The threshold pair comes from `config` and not from
## `LB_BRIDGE_DEFAULTS` of `est_bridge.R`, so a registry entry can
## change it.
##
## `METHOD_REGISTRY$cvbridge_marg$config` sets `mcse_gate = Inf` and
## `gap_wide = Inf`, so the rescue never applies on this method. The
## MM-mean rescue is harmful on `pupil_sigma_group` (measured cross-rep
## sd 10.7 against 0.83), and the plain bridge is the reference of that
## cell. Both thresholds at `Inf` mean "rescue off": the flag is FALSE
## on every fold, including a fold whose plain bridge failed. Then
## `elpd_cvbridge_marg` is the plain (NA) value. Without that rule a
## failed bridge would use the MM component, which the reference policy
## rejects on this cell. `mm_cvbridge_marg_applied` stays a column, so
## an audit can see that the rescue was off and not absent.
#' @noRd
est_cvbridge_marg <- function(ad, spec, full, fold, config, rep_id, sampling,
                           memo) {
  .lb_int_require_fit(full, spec, "cvbridge_marg",
                      "the pure-marginal fits of <cell>_marginal_w.stan")
  cfg <- utils::modifyList(LB_INTBRIDGE_DEFAULTS, config %||% list())
  p <- .lb_marginal_fits(ad, spec, rep_id, fold, sampling, memo, cfg)
  bb <- .lb_cvbridge_run(p$full, p$fold, ad)
  e_plain <- suppressWarnings(as.numeric(bb$elpd %||% NA_real_))
  m_plain <- suppressWarnings(as.numeric(bb$mcse %||% NA_real_))
  ## The threshold pair comes from this method's config, and
  ## the predicate is `est_bridge.R`'s [.lb_bridge_suspect()], so
  ## `cvbridge_marg` and `cvbridge_mmall` use one definition.
  gate_cfg <- list(mcse_gate = cfg$mcse_gate, gap_wide = cfg$gap_wide)
  rescue_off <- !is.finite(gate_cfg$mcse_gate) && !is.finite(gate_cfg$gap_wide)
  flagged <- if (isTRUE(rescue_off)) FALSE
             else isTRUE(.lb_bridge_suspect(bb, gate_cfg))
  applied <- FALSE
  elpd <- e_plain
  mcse <- m_plain
  mcse_ln <- suppressWarnings(as.numeric(bb$mcse_lognormal %||% NA_real_))
  ## The cross-density gap of the component that gives the reported value, as
  ## `gap_cvbridge` / `gap_cvbridge_mmall`. The audit flag reads it.
  gap <- suppressWarnings(as.numeric(bb$gap %||% NA_real_))
  dratio <- suppressWarnings(as.numeric(bb$dcheck_ratio %||% NA_real_))
  if (isTRUE(flagged)) {
    r <- .lb_cvbridge_mmall_run(p$full, p$fold, ad,
                               mm_mode = cfg$mm_modes[1L])
    e_mm <- suppressWarnings(as.numeric(r$elpd %||% NA_real_))
    if (is.finite(e_mm)) {
      applied <- TRUE
      elpd <- e_mm
      mcse <- suppressWarnings(as.numeric(r$mcse %||% NA_real_))
      mcse_ln <- suppressWarnings(as.numeric(r$mcse_lognormal %||% NA_real_))
      gap <- suppressWarnings(as.numeric(r$gap %||% NA_real_))
      dratio <- suppressWarnings(as.numeric(r$dcheck_ratio %||% NA_real_))
    }
  }
  .lb_assert_columns(list(elpd_cvbridge_marg = elpd, mcse_cvbridge_marg = mcse,
                          mcse_cvbridge_marg_lognormal = mcse_ln[1L],
                          gap_cvbridge_marg = gap[1L],
                          dcheck_ratio_cvbridge_marg = dratio[1L],
                          mm_cvbridge_marg_applied = applied),
                     "cvbridge_marg")
}

# ── The Laplace marginal of integration mode `la` ──────────────────────
##
## Mode `la` replaces the inner integral
## `I_g(phi) = int p(y_g | b, phi) N(b | 0, K(phi)) db` by its Laplace
## approximation: find the mode `b*` of the log integrand, take the
## Hessian there, and report
## `log I_g ~= log f(b*) + (M/2) log(2 pi) + 0.5 log det (-H)^-1`.
## Stan's `laplace_marginal_tol()` does this inside the model; the R
## version below is the same arithmetic:
##
##   [group_log_lik_latent()]   group log-likelihood on a matrix of latents
##   [laplace_log_integrand()]  log f(b) = log N(b | 0, K) + log p(y_g | b)
##   [fd_hessian()]             central finite-difference Hessian
##   [laplace_marginal()]       the `optim(method = "BFGS")` mode-find
##
## The IS correction itself (`M_IS` draws from the fitted normal, the
## self-normalized weights and the Jensen debias) is `psis_int_la_isc`
## in `R/est_isc.R`.
##
## `mvtnorm` is not a dependency of this package, so the multivariate
## normal density is written out.

## log N(b | mu, Sigma) for the rows of `B`, by Cholesky.
#' @noRd
.lb_mvn_log_density <- function(B, mu, Sigma) {
  B <- if (is.null(dim(B))) matrix(B, 1L, length(mu)) else as.matrix(B)
  m <- length(mu)
  ch <- chol(Sigma)
  d <- sweep(B, 2L, mu, "-")
  z <- backsolve(ch, t(d), transpose = TRUE)
  -0.5 * (m * log(2 * pi) + 2 * sum(log(diag(ch))) + colSums(z * z))
}

## `log(1 + exp(x))`, overflow-safe.
#' @noRd
.lb_log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))

#' Group log-likelihood at a matrix of group-level latents
#'
#' `log p(y_g | b)` for every row of `B`, for the three families whose
#' marginal is approximated with Laplace. Argument aliasing:
#' `cutp` carries the cutpoint vector for `cumulative` and the scalar
#' `phi` for `beta_binomial`.
#'
#' @param B `M x M_1` matrix of group-level latents (or a vector).
#' @param mu_fix Length-`n_g` vector of the fixed part of the linear
#'   predictor.
#' @param Zg `n_g x M_1` group-level design matrix.
#' @param Yg Length-`n_g` response.
#' @param Tg Length-`n_g` trial counts (`beta_binomial`), else `NA`.
#' @param cutp Cutpoints (`cumulative`) or `phi` (`beta_binomial`).
#' @param family_name `"bernoulli"`, `"beta_binomial"` or `"cumulative"`.
#' @return Numeric vector of length `nrow(B)`.
#' @export
group_log_lik_latent <- function(B, mu_fix, Zg, Yg, Tg, cutp, family_name) {
  B <- if (is.null(dim(B))) matrix(B, 1L, ncol(as.matrix(Zg))) else as.matrix(B)
  e <- matrix(mu_fix, nrow(B), length(mu_fix), byrow = TRUE) + B %*% t(Zg)
  if (identical(family_name, "bernoulli")) {
    return(rowSums(matrix(Yg, nrow(e), length(Yg), byrow = TRUE) * e -
                     .lb_log1pexp(e)))
  }
  if (identical(family_name, "beta_binomial")) {
    phi <- cutp
    mu <- pmin(pmax(stats::plogis(e), 1e-12), 1 - 1e-12)
    a <- mu * phi
    bp <- (1 - mu) * phi
    ym <- matrix(Yg, nrow(e), length(Yg), byrow = TRUE)
    tm <- matrix(Tg, nrow(e), length(Tg), byrow = TRUE)
    return(rowSums(matrix(lchoose(Tg, Yg), nrow(e), length(Yg), byrow = TRUE) +
                     lbeta(ym + a, tm - ym + bp) - lbeta(a, bp)))
  }
  if (!identical(family_name, "cumulative"))
    stop(sprintf(paste0("group_log_lik_latent: family %s has no Laplace ",
                        "marginal here; mode `la` is defined for bernoulli, ",
                        "beta_binomial and cumulative"), family_name))
  nthres <- length(cutp)
  k_cat <- nthres + 1L
  acc <- numeric(nrow(e))
  for (i in seq_along(Yg)) {
    y <- Yg[i]
    ei <- e[, i]
    acc <- acc + if (y == 1L) {
      stats::plogis(cutp[1L] - ei, log.p = TRUE)
    } else if (y == k_cat) {
      stats::plogis(ei - cutp[nthres], log.p = TRUE)
    } else {
      log(stats::plogis(cutp[y] - ei) - stats::plogis(cutp[y - 1L] - ei))
    }
  }
  acc
}

#' Log integrand of the group marginal
#'
#' `log f(b) = log N(b | 0, K) + log p(y_g | b)`, the function mode `la`
#' approximates.
#'
#' @inheritParams group_log_lik_latent
#' @param Kcov `M_1 x M_1` prior covariance of the group-level
#'   parameters, `K(phi)`.
#' @return A function of a matrix (or vector) of latents.
#' @export
laplace_log_integrand <- function(Kcov, mu_fix, Zg, Yg, Tg, cutp,
                                  family_name) {
  m1 <- ncol(as.matrix(Kcov))
  mu0 <- rep(0, m1)
  function(B) {
    B <- if (is.null(dim(B))) matrix(B, 1L, m1) else as.matrix(B)
    .lb_mvn_log_density(B, mu0, Kcov) +
      group_log_lik_latent(B, mu_fix, Zg, Yg, Tg, cutp, family_name)
  }
}

#' Central finite-difference Hessian
#'
#' The diagonal comes from the three-point second difference and the
#' off-diagonal from the four-point cross difference, both at
#' `h = 1e-4`.
#'
#' @param f Scalar function of a length-`M` numeric vector.
#' @param x Point at which to differentiate.
#' @param h Step.
#' @return `M x M` symmetric matrix.
#' @export
fd_hessian <- function(f, x, h = 1e-4) {
  m <- length(x)
  hs <- matrix(0, m, m)
  f0 <- f(x)
  for (i in seq_len(m)) {
    xp <- x; xp[i] <- xp[i] + h
    xm <- x; xm[i] <- xm[i] - h
    hs[i, i] <- (f(xp) - 2 * f0 + f(xm)) / (h * h)
  }
  if (m > 1L) for (i in 1:(m - 1L)) for (j in (i + 1L):m) {
    xpp <- x; xpp[i] <- xpp[i] + h; xpp[j] <- xpp[j] + h
    xpm <- x; xpm[i] <- xpm[i] + h; xpm[j] <- xpm[j] - h
    xmp <- x; xmp[i] <- xmp[i] - h; xmp[j] <- xmp[j] + h
    xmm <- x; xmm[i] <- xmm[i] - h; xmm[j] <- xmm[j] - h
    hs[i, j] <- hs[j, i] <- (f(xpp) - f(xpm) - f(xmp) + f(xmm)) / (4 * h * h)
  }
  hs
}

#' Laplace approximation of a group marginal
#'
#' Mode-find with `optim(method = "BFGS", maxit = 200, reltol = 1e-10)`,
#' finite-difference Hessian, and
#' `log I ~= log f(b*) + (M/2) log(2 pi) + 0.5 log det Sigma`, with
#' `Sigma = (-H)^-1` and a `1e-6` ridge fallback when the
#' Cholesky of `-H` fails. This is what integration mode `la` computes
#' inside Stan; the R version exists to document it, to test it, and as
#' the proposal `psis_int_la_isc` corrects (`R/est_isc.R`).
#'
#' @param logf Log integrand, from [laplace_log_integrand()].
#' @param init Starting point of the mode-find; a good choice is the
#'   fit's own `r_1_*` draw for that group.
#' @param dim Dimension `M_1`; taken from `init` when `NULL`.
#' @return List with `log_marginal`, `mode`, `sigma` (the covariance),
#'   `hessian` and `converged`.
#' @export
#' @examples
#' f <- function(b) -0.5 * rowSums(as.matrix(b)^2)
#' laplace_marginal(f, 0.3)$log_marginal   # 0.5 * log(2 * pi)
laplace_marginal <- function(logf, init, dim = NULL) {
  m1 <- as.integer(dim %||% length(init))
  f1 <- function(b) as.numeric(logf(matrix(b, 1L, m1)))
  opt <- stats::optim(init, function(b) -f1(b), method = "BFGS",
                      control = list(maxit = 200L, reltol = 1e-10))
  mode <- opt$par
  hs <- fd_hessian(f1, mode)
  sigma <- tryCatch(chol2inv(chol(-hs)), error = function(e) NULL)
  if (is.null(sigma))
    sigma <- tryCatch(solve(-hs + diag(1e-6, m1)), error = function(e) NULL)
  if (is.null(sigma))
    return(list(log_marginal = NA_real_, mode = mode, sigma = NULL,
                hessian = hs, converged = FALSE))
  ld <- determinant(sigma, logarithm = TRUE)
  ## A non-positive determinant means the Hessian is not negative
  ## definite, i.e. the point is not a maximum: report NA and not a
  ## number built from `log(negative)`.
  lm <- if (as.numeric(ld$sign) > 0)
          f1(mode) + 0.5 * m1 * log(2 * pi) + 0.5 * as.numeric(ld$modulus)
        else NA_real_
  list(log_marginal = lm, mode = mode, sigma = sigma, hessian = hs,
       converged = identical(opt$convergence, 0L))
}
