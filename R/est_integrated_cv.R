## est_integrated_cv.R --- integrated brute force and integrated mixture
## importance sampling.
##
## "Integrated" means the held-out score of a group integrates the
## group's own random effects out: `log M_g(theta) = log int p(y_g |
## theta, b_g) p(b_g | theta) db_g`. The cell's integrate-loo program
## (`spec$programs$int`, mode `an` / `qu` / `la`) evaluates `log M_g` as
## generated quantities on any set of posterior draws. The two families
## here differ only in which draws they pass:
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
##
## Brute force uses no importance sampling, so it has the usual downward
## Jensen bias at finite S; its diagnostics are those of `brute`
## (`.lb_bf_vector_stats()`, `R/est_bridge.R`). Integrated MixIS has the
## columns and diagnostics of `mixis` (`R/est_mixis.R`).
##
## The mode is part of the method id, as for `psis_int_an` / `_qu` /
## `_la`: a cell supports the modes in `spec$integration`, and
## `integration_resolve()` refuses any other.

# ── Shared helpers ─────────────────────────────────────────────────────

## The integrated S x n_folds matrix of any bundle with a non-NULL fit,
## memoized under `<key>_<mode>`. One generated-quantities pass serves all
## folds that read the same bundle.
#' @noRd
.lb_int_gq_bundle <- function(ad, spec, bundle, mode, memo, key) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, mode, "int")
  memo_get(memo, sprintf("%s_%s", key, res$mode),
           function() .lb_integrated_gq(ad, spec, bundle, res))
}

## Memo-key suffix that keeps the integrated MixIS variants apart from the
## conditional ones (`.lb_mixis_core()`).
#' @noRd
.lb_mixis_int_suffix <- function(cfg)
  if (is.null(cfg$int_mode)) "" else sprintf("_int_%s", cfg$int_mode)

## The eight columns of a brute-force estimate, under the method id `id`.
## The `_hybrid` pair is the truncGPD bias predictor and MCSE at the
## hybrid bound `min(physical, max_s exp(ll_full_s))` (see
## [.lb_bf_vector_stats()]). The LOGO audit reads it as the bias
## predictor of `brute_int_<m>`. `k_truncgpd_<id>` is the shape of the same
## truncGPD fit: the k of the `brute` flag rule (`R/audit.R`).
#' @noRd
.lb_bf_int_columns <- function(st, id) {
  out <- list(as.numeric(st$elpd), as.numeric(st$mcse), as.numeric(st$k),
              as.numeric(st$bias_truncgpd), as.numeric(st$mcse_truncgpd),
              as.numeric(st$bias_truncgpd_hybrid),
              as.numeric(st$mcse_truncgpd_hybrid),
              as.numeric(st$k_truncgpd))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "k_%s",
                          "bias_jensen_truncgpd_%s", "mcse_truncgpd_%s",
                          "bias_jensen_truncgpd_%s_hybrid",
                          "mcse_truncgpd_%s_hybrid", "k_truncgpd_%s"), id)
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
                         sprintf("int_gq_fold%d", as.integer(fold)))
  ll <- as.numeric(m[, as.integer(fold)])
  ## The bounds are the conditional ones of `brute`: the physical
  ## bound of the held-out group under the refit draws and the full-data
  ## bound of the conditional log-likelihood. The marginal `M_g(theta)` is at
  ## most the supremum of the conditional likelihood, so both stay valid.
  obs <- .lb_fold_obs(ad, spec, fold, memo)
  bd <- .lb_bf_bounds(ad, spec, refit, obs, full, fold, memo, who)
  .lb_bf_int_columns(.lb_bf_vector_stats(ll, .lb_n_chains(sampling, refit),
                                         y_max = bd$y_max,
                                         y_max_full = bd$y_max_full), id)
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

# ── Integrated brute force: `brute_marg` (marginal-model refit) ────────

## The fold's pure-marginal fit is shared with `cvbridge_marg` and
## `mlbridge_marg`: one memo key and one fit function
## ([.lb_marginal_fit()]) with the retry count of
## [.lb_marginal_fits()], so the method order inside a task does not add
## a fit.
##
## No bound. The adapter's `y_bound()` reads the conditional model and
## not the marginal fit. The full-data bound needs the full marginal fit,
## which this method does not make. So the physical pair has `y_max =
## Inf` (the `S^k` cap) and the `_hybrid` pair is NA. The audit bias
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
  .lb_bf_int_columns(.lb_bf_vector_stats(ll, .lb_n_chains(sampling, b)),
                     "brute_marg")
}

# ── Integrated MixIS ───────────────────────────────────────────────────

#' @noRd
.lb_est_mixis_int <- function(ad, spec, full, fold, config, rep_id, sampling,
                              memo, mode, balanced, id) {
  cfg <- .lb_mixis_config(utils::modifyList(
    config %||% list(),
    list(balanced = balanced,
         int_mode = (config %||% list())$mode %||% mode)))
  cfg$mode <- NULL
  who <- sprintf("est_%s", id)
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
