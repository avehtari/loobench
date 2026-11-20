## est_psis.R --- PSIS-LOO and PSIS-LOGO (`psis`), plus the three
## helpers every fast estimator shares.
##
## THE COLUMNS (PSIS: Vehtari et al. 2017, 2024):
##
##   psis        PSIS on the fold's log-likelihood vector, with
##               `r_eff = 1` for the smoothing
##               (`loo::loo(ll, r_eff = 1, ...)`).
##                 elpd_psis         the pointwise `elpd_loo`
##                 mcse_psis         the delta-form MCSE of the influence
##                                   series of the PSIS weights
##                 mcse_psis_loopkg  the pointwise `mcse_elpd_loo` of loo,
##                                   corrected with the per-observation
##                                   r_eff of the likelihood
##                 k_psis            the Pareto-k diagnostic
##               On a LOGO cell the same recipe runs on the
##               group-summed matrix: column `g` is the sum of the
##               group's per-observation log-likelihoods, and the
##               group effects are not integrated out.
##
## `mcse_psis` is `sqrt(sum_s L_s^2 / r_eff)`, with the influence
## `L_s = w_s (exp(ll_s - elpd) - 1)` and `r_eff = ess_basic(L) / S`
## clipped to `[1e-3, 1]`: the per-fold term of [ij_total_mcse()].
## `mcse_psis_loopkg` is the comparison variant of the loo package. Neither
## is the truncGPD MCSE, and a truncGPD MCSE is not part of this
## method's contract (`METHOD_REGISTRY$psis$columns`).
##
## The parts of the recipe (PSIS smoothing, the two MCSEs, the
## Pareto-k) are in `R/diagnostics.R` as `psis_elpd_fold()`. This
## file passes a fold's log-likelihood vector to it and names the
## columns. Do not add a second PSIS implementation here.

# ── Shared fold helpers (also used by R/est_mm.R) ──────────────────────

## The fold's log-likelihood vector, through the memo.
##
## `data` and `log_lik` are memo keys (`R/memo.R`): a load of the cell
## data or a rebuild of the S x N matrix once per method has a
## measurable cost. For a LOO fold `fold_obs()` gives one observation
## and the vector is that column. For a LOGO fold it gives the group's
## observations and `log_lik_fold()` sums them, which is the definition
## of the LOGO fold term.
#' @noRd
.lb_fold_log_lik <- function(ad, spec, full, fold, memo, who = "estimator") {
  spec <- resolve_model(spec)
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  obs <- fold_obs(spec, data, fold)
  ll <- memo_get(memo, "log_lik",
                 function() full$log_lik %||% ad$extract_log_lik(full))
  if (is.null(ll))
    stop(sprintf(paste0("%s(%s): the full-fit bundle has no log_lik. The ",
                        "adapter's extract_log_lik() returned NULL, so no ",
                        "importance-sampling method can run on this cell."),
                 who, spec$id))
  full$log_lik <- ll
  ## The list holds `data` and `bundle`, so the cell-total IJ can build
  ## the full fold matrix without a second `load_data()` /
  ## `extract_log_lik()` call. This is necessary when `memo = NULL` (the
  ## documented way to call an estimator outside `run_task()`), because
  ## then nothing is cached.
  list(obs = obs, log_lik = ad$log_lik_fold(full, obs), data = data,
       bundle = full)
}

## Chain count for the autocorrelation (r_eff) corrections. The fit
## object is authoritative (`fit$num_chains()`); a draws-only bundle
## falls back to the sampler settings, then to 1.
#' @noRd
.lb_n_chains <- function(sampling = NULL, full = NULL) {
  n <- tryCatch(full$fit$num_chains(), error = function(e) NULL)
  if (is.null(n) || !length(n) || !is.finite(n))
    n <- (sampling %||% list())$chains
  if (is.null(n) || !length(n) || !is.finite(n)) n <- 1L
  max(1L, as.integer(n))
}

# ── Exported fold helpers for a methods file ──────────────────────────

## A user method sees exported functions only (`read_methods()`), so the
## two fold helpers above have exported wrappers.

#' Per-draw log-likelihood of one fold
#'
#' The log-likelihood of the held-out part of one fold, evaluated at
#' every draw of the full fit. On a LOO cell the fold is one
#' observation; on a LOGO cell it is the sum over the observations of
#' the group. An estimator in a methods file ([read_methods()]) calls
#' this function to get the vector that its importance sampling needs.
#'
#' @param ad Adapter of the cell, as `run_task()` passes it to the
#'   estimator.
#' @param spec Cell id or registry entry.
#' @param full The full-fit bundle ([fit_bundle()]).
#' @param fold Fold id: the observation index on a LOO cell, the group
#'   index on a LOGO cell.
#' @param memo A [memo_new()] environment, or `NULL` (no cache). An
#'   estimator passes the `memo` it received, so the cell data and the
#'   log-likelihood matrix are read once per fold.
#' @return Numeric vector of length S (the number of draws).
#' @export
#' @examples
#' \dontrun{
#' ## Inside the `estimate` function of a method entry.
#' ll <- fold_log_lik(ad, spec, full, fold, memo)
#' psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))
#' }
fold_log_lik <- function(ad, spec, full, fold, memo = NULL)
  .lb_fold_log_lik(ad, spec, full, fold, memo, who = "fold_log_lik")$log_lik

#' Chain count of a fit
#'
#' The number of MCMC chains that produced the draws, for the
#' autocorrelation (r_eff) corrections of an MCSE. The fit object is
#' authoritative; a draws-only bundle falls back to the sampler
#' settings, then to 1.
#'
#' @param sampling The sampler settings of the task
#'   ([SAMPLING_DEFAULTS]), or `NULL`.
#' @param full The full-fit bundle ([fit_bundle()]), or `NULL`.
#' @return One integer, at least 1.
#' @export
#' @examples
#' fold_n_chains(list(chains = 4L))
#' fold_n_chains(NULL, NULL)
fold_n_chains <- function(sampling = NULL, full = NULL)
  .lb_n_chains(sampling, full)

## The estimator contract: the names of the returned list must match
## `METHOD_REGISTRY[[id]]$columns` exactly. Check it here, where
## the message names the method, instead of in `assert_schema()`, which
## runs after the fold checkpoint is written and never stops.
#' @noRd
.lb_assert_columns <- function(out, id) {
  need <- method_columns(id)
  if (!identical(names(out), need))
    stop(sprintf(paste0("est_%s(): returned columns %s, the registry ",
                        "contract is %s"),
                 id, paste(names(out), collapse = ", "),
                 paste(need, collapse = ", ")))
  out
}

# ── The cell-total IJ MCSE of the PSIS family ─────────────────────────
##
## The PSIS family reports the covariance-aware infinitesimal-jackknife
## (IJ) cell-total MCSE `mcse_<id>_ij` instead of the per-fold RSS.
## Every PSIS variant reweights one full fit across all folds, so the
## per-fold errors are positively correlated and the RSS understates the
## realized cross-rep SD by 1.4 to 2 times. The audit reads the column
## with `mcse_cell_total = TRUE`. It keeps the per-fold truncGPD Jensen
## `bias_pred`, because the IJ is variance-only. The members are `psis`,
## `psis_int_{an,la,qu}` and `psis_int_la_isc`.
##
## The IJ MCSE is a per-rep scalar repeated on every fold row, as
## `k_mixis_common` is (`R/est_mixis.R`). It depends only on the full
## fit, so any fold subset can compute it and no method needs
## `needs = "all_folds"` for it.

## The full S x n_folds fold matrix, from what `.lb_fold_log_lik()`
## already loaded. `.lb_mixis_fold_matrix()` (`R/est_mixis.R`) is the
## package's one definition of "the fold matrix": the `log_lik` matrix
## itself on a LOO cell, the group sums on a LOGO cell.
#' @noRd
.lb_psis_fold_matrix <- function(ad, spec, f, who) {
  .lb_mixis_fold_matrix(ad, resolve_model(spec), f$bundle, f$data, who,
                        "full-fit")
}

## The `mcse_<id>_ij` scalar of one method, memoized at cell level.
##
## Two keys, both without a fold id, so `memo_purge_fold()` keeps them
## (`R/memo.R`): `ij_loo_<id>` holds the `loo::loo(..., save_psis =
## TRUE)` object of the full matrix, and `ij_mcse_<id>` holds the
## scalar. The `loo` call uses `r_eff = 1`, the convention that
## [psis_elpd_fold()] applies to every per-fold PSIS call of this
## package, the integrated family included. The two sides therefore
## share one PSIS weight set.
##
## The function never raises an error. A failure gives `NA_real_`,
## because the column is a diagnostic and its failure must not make a
## rep fail. The audit falls back to the per-fold RSS on an absent or
## all-NA column.
#' @noRd
.lb_ij_cell_mcse <- function(ll_full, n_chains, id, memo) {
  memo_get(memo, sprintf("ij_mcse_%s", id), function() {
    tryCatch({
      ll <- as.matrix(ll_full)
      lo <- memo_get(memo, sprintf("ij_loo_%s", id), function()
        suppressWarnings(loo::loo(ll, r_eff = 1, save_psis = TRUE)))
      as.numeric(ij_total_mcse(ll, lo, n_chains = n_chains))
    }, error = function(e) {
      lb_log("est_%s: the cell-total IJ MCSE failed (%s); reporting NA", id,
             conditionMessage(e))
      NA_real_
    })
  })
}

# ── PSIS on one fold ───────────────────────────────────────────────────

## One method's PSIS columns: `elpd_<id>`, `mcse_<id>`, `k_<id>`, and
## `mcse_<id>_ij` when the method declares the cell-total IJ.
## [psis_elpd_fold()] (`R/diagnostics.R`) is the whole per-fold recipe; a
## vector input gives scalars back.
##
## `bias_jensen_truncgpd_<id>` is the per-fold truncGPD Jensen bias
## predictor [psis_truncgpd_bias()] (`R/diagnostics.R`). The audit sums
## it per rep into `tot_bias_pred`.
#' @noRd
.lb_psis_columns <- function(log_lik_vec, n_chains, id, ij_mcse = NULL) {
  d <- psis_elpd_fold(log_lik_vec, n_chains = n_chains)
  out <- list(as.numeric(d$elpd), as.numeric(d$mcse),
              as.numeric(d$mcse_loopkg), as.numeric(d$k))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "mcse_%s_loopkg", "k_%s"), id)
  if (!is.null(ij_mcse))
    out[[sprintf("mcse_%s_ij", id)]] <- as.numeric(ij_mcse)
  out[[sprintf("bias_jensen_truncgpd_%s", id)]] <-
    psis_truncgpd_bias(log_lik_vec, n_chains,
                       log_weights = .lb_psis_fold_log_weights(d))
  .lb_assert_columns(out, id)
}

## The PSIS log weights of a one-fold [psis_elpd_fold()] result, for
## [psis_truncgpd_bias()], so that the predictor does not run PSIS a
## second time. NULL when the `loo` object has no PSIS object.
#' @noRd
.lb_psis_fold_log_weights <- function(d) {
  lw <- d$psis_loo$psis_object$log_weights
  if (is.null(lw)) NULL else as.numeric(as.matrix(lw)[, 1L])
}

# ── Estimators ─────────────────────────────────────────────────────────

## PSIS on the fold's log-likelihood vector: one observation on a LOO
## cell, the group sum on a LOGO cell ([.lb_fold_log_lik()]). The
## importance ratios are r_s = 1 / p(y_fold | theta_s), i.e. the raw
## log ratios are `-log_lik`; `psis_elpd_fold()` does the smoothing
## and the two MCSEs. The cell-total matrix of the IJ MCSE is the
## fold matrix: one column per fold.
#' @noRd
est_psis <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  f <- .lb_fold_log_lik(ad, spec, full, fold, memo, who = "est_psis")
  n_ch <- .lb_n_chains(sampling, full)
  ij <- .lb_ij_cell_mcse(.lb_psis_fold_matrix(ad, spec, f, "est_psis"),
                         n_ch, "psis", memo)
  .lb_psis_columns(f$log_lik, n_ch, "psis", ij)
}
