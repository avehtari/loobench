## est_integrated_cv.R --- integrated brute force, integrated mixture
## importance sampling and the integrated CV bridge.
##
## "Integrated" means the held-out score of a group integrates the
## group's own random effects out: `log M_g(theta) = log int p(y_g |
## theta, b_g) p(b_g | theta) db_g`. The cell's integrate-loo program
## (`spec$programs$int`, mode `an` / `qu` / `la`) evaluates `log M_g` as
## generated quantities on any set of posterior draws. The methods here
## differ in which draws they pass:
##
##   brute_int_<mode>  the draws of the fold refit (the ordinary
##                           conditional model without group g):
##                           `elpd_g = log mean_s M_g(theta_s)`.
##   brute_marg       the draws of the pure-marginal model refitted
##                           without group g (`fit_marginal(fold)`), which
##                           emits `log M_g` itself (the pupil cells).
##   mixis_int_<mode>        the draws of the mixture fit that `mixis`
##   mixis_bal_int_<mode>    (`mixis_bal`) already makes, with the MixIS
##                           closed form applied to the S x G matrix of
##                           `log M_g`. No extra MCMC run.
##   cvbridge_int_<mode>     the draws of the fold refit AND of the full
##                           fit: the CV bridge between the two marginal
##                           posteriors, on `log M_g` at both draw sets.
##
## Brute force uses no importance sampling, so it has the usual downward
## Jensen bias at finite S; its diagnostics are those of `brute`
## (`.lb_bf_vector_stats()`, `R/est_bridge.R`). Integrated MixIS has the
## columns and diagnostics of `mixis` (`R/est_mixis.R`).
##
## The mode is part of the method id, as for `psis_int_an` / `_qu` /
## `_la`: a cell supports the modes in `spec$integration`, and
## `integration_resolve()` refuses any other.
##
## `brute_int_<mode>` also runs on a LOO cell with an integrate-loo
## program. The GQ pass uses the full-data Stan data, so column i at the
## draws of the refit without observation i is
## `log p(y_i | y_{g(i)\i}, theta)`, the integrated held-out score of
## `psis_int_<mode>`: `elpd_i = log mean_s p(y_i | y_{g(i)\i}, theta_s)`.
## On a LOO cell, `mixis_int_<mode>` and `mixis_bal_int_<mode>` apply the
## MixIS closed form to the S x N matrix of
## `log p(y_i | y_{g(i)\i}, theta)` at the mixture draws.
##
## Three further methods replace the integrate-loo program by the cell's
## ISC shell (`R/est_isc.R`), which corrects the Laplace marginal of
## every draw by inner importance sampling:
##
##   brute_int_la_isc        the fold refit, corrected at the held-out
##                           group only (`isc_group`)
##   mixis_int_la_isc        the mixture draws of `mixis`, corrected at
##   mixis_bal_int_la_isc    every group (`mixis_bal` for the balanced
##                           variant)
##
## They need `programs$isc` and not `programs$int`, and their id ends in
## `la_isc` instead of a plain mode. `la_isc` is NOT a value of
## `spec$integration`; `LB_MIXIS_INT_ISC` below says where it is used.

# ── Shared helpers ─────────────────────────────────────────────────────

## The integrated S x n_folds matrix of any bundle with a non-NULL fit,
## memoized under `<key>_<mode>`. One generated-quantities pass serves all
## folds that read the same bundle. `fold` (a fold refit, whose key holds
## the fold) limits the pass to the group of that fold where the program
## declares `int_group`; the other columns are then NaN.
#' @noRd
.lb_int_gq_bundle <- function(ad, spec, bundle, mode, memo, key, fold = NULL) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, mode, "int")
  memo_get(memo, sprintf("%s_%s", key, res$mode),
           function() .lb_integrated_gq(ad, spec, bundle, res, fold = fold))
}

## The `int_mode` value of the two ISC MixIS methods. It is NOT an
## integration mode of [integration_resolve()]: no integrate-loo program
## emits `la_isc`, and the cell's `integration` field never holds it.
## `.lb_mixis_core_run()` branches on it and runs the ISC shell instead
## (`R/est_isc.R`). Only `.lb_est_mixis_int_isc()` sets it; the plain
## `mixis_int_<mode>` path refuses it.
LB_MIXIS_INT_ISC <- "la_isc"

## Memo-key suffix that keeps the integrated MixIS variants apart from the
## conditional ones (`.lb_mixis_core()`). With `int_mode = "la_isc"` it
## gives `_int_la_isc`, so [.lb_mixis_method_id()] returns
## `mixis_int_la_isc` / `mixis_bal_int_la_isc`.
#' @noRd
.lb_mixis_int_suffix <- function(cfg)
  if (is.null(cfg$int_mode)) "" else sprintf("_int_%s", cfg$int_mode)

## The fourteen columns of a brute-force estimate, under the method id
## `id`. `mcse_<id>_lognormal` is the loo Eq. 6 variant of `mcse_<id>`.
## The `_hybrid` pair is the truncGPD bias predictor and MCSE at the
## hybrid bound `min(physical, max_s exp(ll_full_s))` (see
## [.lb_bf_vector_stats()]). The LOGO audit reads it as the bias
## predictor of `brute_int_<m>`. `k_truncgpd_<id>` is the shape of the same
## truncGPD fit: the k of the `brute` flag rule (`R/audit.R`). The
## truncGPD MCSE divides the variance by `S relESS`; the `_sdiv` columns
## divide by `S`; `rel_ess_truncgpd_<id>` is the relESS.
#' @noRd
.lb_bf_int_columns <- function(st, id) {
  out <- list(as.numeric(st$elpd), as.numeric(st$mcse),
              as.numeric(st$mcse_lognormal), as.numeric(st$k),
              as.numeric(st$bias_truncgpd),
              as.numeric(st$bias_truncgpd_sdiv),
              as.numeric(st$mcse_truncgpd),
              as.numeric(st$mcse_truncgpd_sdiv),
              as.numeric(st$bias_truncgpd_hybrid),
              as.numeric(st$bias_truncgpd_hybrid_sdiv),
              as.numeric(st$mcse_truncgpd_hybrid),
              as.numeric(st$mcse_truncgpd_hybrid_sdiv),
              as.numeric(st$k_truncgpd), as.numeric(st$rel_ess))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "mcse_%s_lognormal", "k_%s",
                          "bias_jensen_truncgpd_%s",
                          "bias_jensen_truncgpd_%s_sdiv",
                          "mcse_truncgpd_%s", "mcse_truncgpd_%s_sdiv",
                          "bias_jensen_truncgpd_%s_hybrid",
                          "bias_jensen_truncgpd_%s_hybrid_sdiv",
                          "mcse_truncgpd_%s_hybrid",
                          "mcse_truncgpd_%s_hybrid_sdiv",
                          "k_truncgpd_%s", "rel_ess_truncgpd_%s"), id)
  .lb_assert_columns(out, id)
}

# ── Integrated brute force: `brute_int_<m>` ────────────────────────────

#' @noRd
.lb_est_brute_int <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo, mode, id) {
  spec <- resolve_model(spec)
  mode <- (config %||% list())$mode %||% mode
  who <- sprintf("est_%s", id)
  refit <- .lb_fold_refit(ad, spec, fold, rep_id, sampling, memo)
  .lb_require_fit(refit, sprintf("fold-%s refit", format(fold)), who, spec$id)
  m <- .lb_int_gq_bundle(ad, spec, refit, mode, memo,
                         sprintf("int_gq_fold%d", as.integer(fold)),
                         fold = fold)
  ll <- as.numeric(m[, as.integer(fold)])
  ## The bounds are the conditional ones of `brute`: the physical
  ## bound of the held-out group under the refit draws and the full-data
  ## bound of the conditional log-likelihood. The physical bound stays
  ## valid: `M_g(theta)` is at most the supremum of the conditional
  ## likelihood. The full-data bound is a heuristic, as for `brute`.
  obs <- .lb_fold_obs(ad, spec, fold, memo)
  bd <- .lb_bf_bounds(ad, spec, refit, obs, full, fold, memo, who)
  n_ch <- .lb_n_chains(sampling, refit)
  .lb_memo_draws_record(memo, id, fold, ll, n_ch, bd$p_max, bd$p_max_full,
                        bd$p_max_soft)
  .lb_bf_int_columns(.lb_bf_vector_stats(ll, n_ch, p_max = bd$p_max,
                                         p_max_full = bd$p_max_full,
                                         p_max_soft = bd$p_max_soft), id)
}

#' @noRd
est_brute_int_an <- function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo)
  .lb_est_brute_int(ad, spec, full, fold, config, rep_id, sampling,
                          memo, "an", "brute_int_an")

#' @noRd
est_brute_int_qu <- function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo)
  .lb_est_brute_int(ad, spec, full, fold, config, rep_id, sampling,
                          memo, "qu", "brute_int_qu")

#' @noRd
est_brute_int_la <- function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo)
  .lb_est_brute_int(ad, spec, full, fold, config, rep_id, sampling,
                          memo, "la", "brute_int_la")

# ── Integrated brute force: `brute_int_la_isc` ─────────────────────────

## `brute_int_la` with the per-draw ISC correction. The held-out column
## is the corrected Laplace marginal of the fold refit (`R/est_isc.R`),
## in place of the integrate-loo Laplace marginal. Everything after the
## column is `brute_int_la`: the same two bounds, the same
## [.lb_bf_vector_stats()] and the same fourteen columns.
##
## COST. The pass corrects only the held-out group
## (`isc_group = fold`), so one refit costs one group and not `N_1`
## groups. The other columns of the returned matrix are NaN, and no fold
## reads them: each fold has its own refit and its own memo key.
##
## Non-finite draws are handled as in `brute_int_la`:
## `.lb_bf_vector_stats()` reports NA for the Pareto-k and the truncGPD
## pair, and the elpd follows `logSumExp`. There is no extra refusal.
##
## DEBIAS. `debias = "none"`: the replicates are combined by their plain
## mean on the natural scale. The estimator reports `log mean_s
## M_g(theta_s)`, so the quantity that must be unbiased is
## `M_g(theta_s)` itself, and the replicate mean is already unbiased for
## it. The log-scale term of the other three ISC methods would be an
## overcorrection here ([isc_combine_replicates()]).
#' @noRd
.lb_est_brute_int_isc <- function(ad, spec, full, fold, config, rep_id,
                                  sampling, memo, id) {
  spec <- resolve_model(spec)
  who <- sprintf("est_%s", id)
  f <- suppressWarnings(as.integer(fold))
  cfg <- .lb_isc_config(config)
  .lb_isc_require_engine(cfg, spec, who)
  ## Every refusal before the fold refit: the refit is one MCMC run.
  path <- isc_stan_file(spec)
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  nf <- n_folds(spec, data)
  if (is.na(f) || f < 1L || f > nf)
    stop(sprintf("%s(%s): fold %s outside 1:%d", who, spec$id,
                 paste(format(fold), collapse = " "), nf))
  ## Without the group selector the pass would correct every group, so
  ## one fold would cost `nf` groups instead of one. `isc_standata()`
  ## refuses it too, but only after the refit has run.
  if (!("isc_group" %in% stan_data_vars(path)))
    stop(sprintf(paste0("%s(%s): %s does not declare isc_group, so one fold ",
                        "would correct every one of the %d groups instead of ",
                        "the held-out one. Port the selector into the shell, ",
                        "or run this cell with psis_int_la_isc only."),
                 who, spec$id, basename(path), nf))
  refit <- .lb_fold_refit(ad, spec, fold, rep_id, sampling, memo)
  .lb_require_fit(refit, sprintf("fold-%s refit", format(fold)), who, spec$id)
  m <- .lb_isc_gq_bundle(ad, spec, refit, cfg, memo,
                         sprintf("isc_log_lik_fold%d", f),
                         seed_for(spec, rep_id, f), group = f,
                         debias = "none", who = who,
                         bundle_kind = "fold refit")
  ll <- as.numeric(m[, f])
  obs <- .lb_fold_obs(ad, spec, fold, memo)
  bd <- .lb_bf_bounds(ad, spec, refit, obs, full, fold, memo, who)
  n_ch <- .lb_n_chains(sampling, refit)
  .lb_memo_draws_record(memo, id, f, ll, n_ch, bd$p_max, bd$p_max_full,
                        bd$p_max_soft)
  .lb_bf_int_columns(.lb_bf_vector_stats(ll, n_ch, p_max = bd$p_max,
                                         p_max_full = bd$p_max_full,
                                         p_max_soft = bd$p_max_soft), id)
}

#' @noRd
est_brute_int_la_isc <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo)
  .lb_est_brute_int_isc(ad, spec, full, fold, config, rep_id, sampling,
                        memo, "brute_int_la_isc")

# ── Integrated brute force: `brute_marg` (marginal-model refit) ────────

## The fold's pure-marginal fit is shared with `cvbridge_marg` and
## `mlbridge_marg`: one memo key and one fit function
## ([.lb_marginal_fit()]) with the retry count of
## [.lb_marginal_fits()], so the method order inside a task does not add
## a fit.
##
## No bound. The adapter's `p_bound()` reads the conditional model and
## not the marginal fit. The full-data bound needs the full marginal fit,
## which this method does not make. So the physical pair has `p_max =
## Inf` (the `tau_M` cap) and the `_hybrid` pair is NA. The audit bias
## predictor of this method is the physical column.
#' @noRd
est_brute_marg <- function(ad, spec, full, fold, config, rep_id,
                                  sampling, memo) {
  spec <- resolve_model(spec)
  f <- as.integer(fold)
  cfg <- utils::modifyList(LB_INTBRIDGE_DEFAULTS, config %||% list())
  b <- memo_get(memo, sprintf("marginal_fit_fold%d", f),
                function() .lb_marginal_fit(ad, spec, rep_id, sampling, f,
                                            cfg$n_try_fold))
  if (is.null(b$log_lik_g) || ncol(b$log_lik_g) < f)
    stop(sprintf("est_brute_marg(%s): the fold-%d marginal fit has no log_lik_g column %d",
                 spec$id, f, f))
  ll <- as.numeric(b$log_lik_g[, f])
  n_ch <- .lb_n_chains(sampling, b)
  .lb_memo_draws_record(memo, "brute_marg", f, ll, n_ch)
  .lb_bf_int_columns(.lb_bf_vector_stats(ll, n_ch), "brute_marg")
}

# ── Integrated CV bridge: `cvbridge_int_<m>` ───────────────────────────

## The CV bridge between the full-data and the leave-fold-out posteriors
## of the marginal model, from the draws of the conditional fits. The
## theta-marginal of the conditional posterior is the posterior of the
## marginal model, so the two marginal posteriors differ by the factor
## `M_g(theta)`: `p(theta | y_-g) / p(theta | y) ∝ 1 / M_g(theta)`. The
## bridge (`.lb_bb_core()`, `R/est_bridge.R`) with target = fold and
## proposal = full takes
##
##   l1 = -log M_g(theta) at the fold-refit draws
##   l2 = -log M_g(theta) at the full-fit draws
##
## and gives `elpd_g = -log r`, as `cvbridge`. No marginal model is
## fitted, and no log density is evaluated at the draws of the other
## fit. The two GQ matrices are those of `brute_int_<m>` (the fold
## refit, memo key `int_gq_fold<f>`) and `psis_int_<m>` (the full fit,
## memo key `integrated_log_lik_<m>`), so a task that runs these methods
## too makes no extra GQ pass. There is no MM rescue: the draws of both
## sides are draws of the two marginal posteriors.
#' @noRd
.lb_est_cvbridge_int <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo, mode, id) {
  spec <- resolve_model(spec)
  cfg <- .lb_bridge_config(config)
  mode <- cfg$mode %||% mode
  who <- sprintf("est_%s", id)
  f <- as.integer(fold)
  .lb_int_require_fit(full, spec, id,
                      "the integrate-loo generated-quantities pass on the full fit")
  refit <- .lb_fold_refit(ad, spec, fold, rep_id, sampling, memo)
  .lb_require_fit(refit, sprintf("fold-%s refit", format(fold)), who, spec$id)
  m_fold <- .lb_int_gq_bundle(ad, spec, refit, mode, memo,
                              sprintf("int_gq_fold%d", f), fold = fold)
  m_full <- .lb_int_full_matrix(ad, spec, full, mode, memo)
  ## A draw with a non-finite marginal (a failed quadrature or Laplace
  ## evaluation, or `M_g = 0`) is left out of its side. `n_lp_inf_<id>`
  ## counts the draws left out on both sides, so that a fold with
  ## left-out draws is visible.
  l1 <- -as.numeric(m_fold[, f])
  l2 <- -as.numeric(m_full[, f])
  ok1 <- is.finite(l1)
  ok2 <- is.finite(l2)
  n_drop <- sum(!ok1) + sum(!ok2)
  ij <- isTRUE(cfg$ij_mcse)
  bb <- .lb_bb_core(l1[ok1], l2[ok2], cfg, return_influence = ij)
  out <- list(as.numeric(bb$elpd), as.numeric(bb$mcse),
              as.numeric(bb$mcse_lognormal %||% NA_real_), as.numeric(bb$gap),
              as.numeric(bb$dcheck_ratio %||% NA_real_), as.numeric(n_drop))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "mcse_%s_lognormal", "gap_%s",
                          "dcheck_ratio_%s", "n_lp_inf_%s"), id)
  out <- .lb_assert_columns(out, id)
  n_all <- length(l1) + length(l2)
  if (n_drop > 0.01 * n_all)
    lb_log("[task] %s fold %d: %d of %d draws left out of the bridge%s",
           id, f, n_drop, n_all, if (ij) "; their IJ terms are 0" else "")
  if (ij) {
    ## `config$ij_mcse = TRUE`: the per-fold IJ terms (`.lb_ij_fold_terms()`)
    ## as the `"ij_terms"` attribute, as `est_cvbridge()` does. A left-out
    ## draw does not enter the estimate, so its influence is zero: the
    ## influence vectors get a zero at its index. The other terms keep the
    ## scale of the finite draws. The full-fit side keeps the index of
    ## the full-fit draws, which every fold of the rep shares; the
    ## rep-level sum per draw needs that alignment.
    inf <- bb$influence
    if (!is.null(inf) && !is.null(inf$L1) && !is.null(inf$L2)) {
      inf_1 <- numeric(length(l1))
      inf_1[ok1] <- inf$L1
      inf_2 <- numeric(length(l2))
      inf_2[ok2] <- inf$L2
      bb$influence <- list(L1 = inf_1, L2 = inf_2)
    }
    attr(out, "ij_terms") <- stats::setNames(
      list(.lb_ij_fold_terms(bb, .lb_n_chains(sampling, refit))), id)
  }
  out
}

#' @noRd
est_cvbridge_int_an <- function(ad, spec, full, fold, config, rep_id,
                                sampling, memo)
  .lb_est_cvbridge_int(ad, spec, full, fold, config, rep_id, sampling,
                       memo, "an", "cvbridge_int_an")

#' @noRd
est_cvbridge_int_qu <- function(ad, spec, full, fold, config, rep_id,
                                sampling, memo)
  .lb_est_cvbridge_int(ad, spec, full, fold, config, rep_id, sampling,
                       memo, "qu", "cvbridge_int_qu")

#' @noRd
est_cvbridge_int_la <- function(ad, spec, full, fold, config, rep_id,
                                sampling, memo)
  .lb_est_cvbridge_int(ad, spec, full, fold, config, rep_id, sampling,
                       memo, "la", "cvbridge_int_la")

# ── Integrated MixIS ───────────────────────────────────────────────────

#' @noRd
.lb_est_mixis_int <- function(ad, spec, full, fold, config, rep_id, sampling,
                              memo, mode, balanced, id) {
  who <- sprintf("est_%s", id)
  int_mode <- (config %||% list())$mode %||% mode
  ## `la_isc` is not an integration mode of the integrate-loo program.
  ## Without this refusal the core would run the ISC shell and the row
  ## would carry the corrected value under the id of the uncorrected
  ## method.
  if (identical(int_mode, LB_MIXIS_INT_ISC)) {
    isc_id <- if (isTRUE(balanced)) "mixis_bal_int_la_isc" else "mixis_int_la_isc"
    stop(sprintf(paste0("%s(): config$mode is \"%s\", which the integrate-loo ",
                        "program does not emit. The per-draw ISC correction is ",
                        "the separate method `%s` (est_%s), which runs the ",
                        "cell's ISC shell."),
                 who, LB_MIXIS_INT_ISC, isc_id, isc_id))
  }
  cfg <- .lb_mixis_config(utils::modifyList(
    config %||% list(),
    list(balanced = balanced, int_mode = int_mode)))
  cfg$mode <- NULL
  core <- .lb_mixis_core(ad, spec, full, cfg, rep_id, sampling, memo, who)
  .lb_mixis_columns(core, resolve_model(spec), fold, id, who)
}

#' @noRd
est_mixis_int_an <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "an", FALSE, "mixis_int_an")

#' @noRd
est_mixis_int_qu <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "qu", FALSE, "mixis_int_qu")

#' @noRd
est_mixis_int_la <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "la", FALSE, "mixis_int_la")

#' @noRd
est_mixis_bal_int_an <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "an", TRUE, "mixis_bal_int_an")

#' @noRd
est_mixis_bal_int_qu <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "qu", TRUE, "mixis_bal_int_qu")

#' @noRd
est_mixis_bal_int_la <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo)
  .lb_est_mixis_int(ad, spec, full, fold, config, rep_id, sampling, memo,
                    "la", TRUE, "mixis_bal_int_la")

# ── Integrated MixIS with the ISC correction ───────────────────────────

## `mixis_int_la` and `mixis_bal_int_la` with the per-draw ISC
## correction. The only difference is the S x G fold matrix on the
## mixture draws: it is the corrected Laplace marginal of the cell's ISC
## shell (`R/est_isc.R`) instead of the Laplace marginal of the
## integrate-loo program. The mixture fit, the MixIS closed form, the
## alpha check, the degeneracy guard, the MCSEs and the diagnostics stay
## as they are, so the six columns are those of `mixis_int_la` under the
## id of this method.
##
## The pass corrects every group: the closed form reads every column of
## the matrix, so `isc_group` stays at its off-value here.
##
## The ISC configuration is `METHOD_REGISTRY$psis_int_la_isc$config`
## through [.lb_isc_config()]. Its `mode` field is dropped: the
## integration mode of these methods is `LB_MIXIS_INT_ISC`, which
## [integration_resolve()] never sees.
#' @noRd
.lb_est_mixis_int_isc <- function(ad, spec, full, fold, config, rep_id,
                                  sampling, memo, balanced, id) {
  spec <- resolve_model(spec)
  who <- sprintf("est_%s", id)
  isc_cfg <- .lb_isc_config(config)
  .lb_isc_require_engine(isc_cfg, spec, who)
  ## The closed form reads every column of the fold matrix, so the pass
  ## must correct every group.
  .lb_isc_require_all_groups(isc_cfg, spec, who)
  ## The shell before the mixture fit: on a cell with no shell the method
  ## does not exist, and the mixture fit is one MCMC run.
  isc_stan_file(spec)
  cfg <- .lb_mixis_config(utils::modifyList(
    isc_cfg, list(balanced = balanced, int_mode = LB_MIXIS_INT_ISC,
                  mode = NULL)))
  core <- .lb_mixis_core(ad, spec, full, cfg, rep_id, sampling, memo, who)
  .lb_mixis_columns(core, spec, fold, id, who)
}

#' @noRd
est_mixis_int_la_isc <- function(ad, spec, full, fold, config, rep_id,
                                 sampling, memo)
  .lb_est_mixis_int_isc(ad, spec, full, fold, config, rep_id, sampling,
                        memo, FALSE, "mixis_int_la_isc")

#' @noRd
est_mixis_bal_int_la_isc <- function(ad, spec, full, fold, config, rep_id,
                                     sampling, memo)
  .lb_est_mixis_int_isc(ad, spec, full, fold, config, rep_id, sampling,
                        memo, TRUE, "mixis_bal_int_la_isc")
