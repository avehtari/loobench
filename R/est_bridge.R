## est_bridge.R --- the four fold-refit methods: `cvbridge`,
## `cvbridge_mmall`, `brute` and `brute_mm`.
##
## All four methods need the fold refit. `cvbridge` is a bridge between
## the full-data posterior and the fold posterior, so it cannot run
## without the fold refit. The registry therefore declares
## `needs = "fold_refit"`, `cost = "slow"` for `cvbridge` and
## `cvbridge_mmall`.
##
## THE METHODS
##
##   cvbridge          CV bridge sampling between two real posteriors
##                     (Meng and Wong 1996; Gronau et al. 2017), with
##                     target = fold and proposal = full:
##                       q22 = log_prob_full(upars_full)   (proposal at proposal)
##                       q21 = log_prob_loo (upars_full)   (target   at proposal)
##                       q12 = log_prob_full(upars_loo)    (proposal at target)
##                       q11 = log_prob_loo (upars_loo)    (target   at target)
##                       l1  = q11 - q12,  l2 = q21 - q22
##                     The Meng-Wong iteration gives `log r`, and
##                     `elpd = -(log r + lstar)`. The MCSE uses the ESS on
##                     both sides. `gap_cvbridge` is the cross-density gap.
##   cvbridge_mmall    the same bridge after a mean moment-matching
##                     transform of the draws:
##                       delta = colMeans(upars_loo) - colMeans(upars_full);
##                       forward(u) = u + delta; backward(u) = u - delta;
##                       log_jac = 0, so no Jacobian correction
##                     q21_mm = log_prob_loo(upars_full + delta),
##                     q12_mm = log_prob_full(upars_loo - delta);
##                     q22 and q11 are reused unchanged, so the plain and
##                     the MM component need 6 log_prob passes, not 8.
##   brute       exact CV by refitting:
##                       elpd = logSumExp(ll) - log(S)
##                     on the fold refit's held-out log-likelihood (LOGO:
##                     the row sum over the group's observations).
##                     `mcse_brute` is the delta-form MCSE with
##                     w_s = 1/S and the `r_eff` of the likelihood;
##                     `mcse_brute_lognormal` is loo Eq. 6 (neither is
##                     the truncGPD MCSE). The tail diagnostics are
##                     `k_brute` and the truncGPD pair
##                     ([truncgpd_mcse()]).
##   brute_mm    `brute` plus importance-weighted moment
##                     matching (Paananen et al. 2021) of the fold refit
##                     on the folds where the moment-matching trigger
##                     fires (see "THE MOMENT-MATCHING TRIGGER"):
##                       iwmm::moment_match(upars_loo, log_prob_prop_fun,
##                         expectation_fun = log_lik at upars,
##                         log_expectation_fun = TRUE, k_threshold = 0.5,
##                         cov_transform = TRUE, split = TRUE then FALSE)
##                       elpd = log(res$expectation)
##                     The MCSE is the delta form on the post-MM draws
##                     with PSIS-smoothed weights ([.lb_mcse_iwmm()]);
##                     the `_lognormal` columns are loo Eq. 6.
##                     The composite `brute_mm` uses the MM value
##                       use_mm <=> the trigger fires AND kf_bf_mm <= 0.7
##
## WHAT IS NOT HERE
##
## * Tail diagnostics of the bridge iteration (`P_numi`, `P_deni`,
##   `ln_sigma_*`, `ratio_*`, `tier_*`, `khat_numi`, `khat_deni`). The
##   bridge trust rule is `{mcse_cvbridge < 0.3, cross_density_gap <= 50}`
##   and does not use them. They also need `posterior::tail_diagnostic()`,
##   which stock `posterior` 1.7.1 does not export, and each call costs
##   0.5 to 1 s per fold per side.
## * The `diag` and `cov` moment-matching bridge variants. They are
##   unstable at any affordable S.
## * A bridge of one posterior against a fitted normal proposal. That is
##   R/bridge_normal.R (the log marginal likelihood of `mlbridge_marg`);
##   it calls `.lb_bb_core()` below, so the package has one Meng-Wong
##   iteration and one MCSE formula.
##
## DIAGNOSTIC CONVENTION
##
##   `gap_cvbridge`, `gap_cvbridge_mmall`   the cross-density gap in
##       nats, `|median(l1) - median(l2)|`, not a Pareto-k. The gap is the
##       second half of the bridge trust pair, and `mcse_cvbridge` is the
##       first. `> 50` is "wide" (possible bias at low MCSE) and `> 500`
##       is "disjoint" (very little overlap; the iteration usually does
##       not converge, and then the estimate is NA). See
##       `.lb_bridge_suspect()`.
##   `k_brute`   the Pareto-k of the raw held-out per-draw
##       likelihood `exp(ll_fold - max(ll_fold))`, on the package
##       convention (`r_eff = 1`, right tail). It is the audit `%flag`
##       source for `brute` and one of the two inputs of the
##       moment-matching trigger.
##   `bias_jensen_truncgpd_brute`, `mcse_truncgpd_brute`
##       the truncGPD pair of [truncgpd_mcse()] on the same vector, at
##       the family-specific physical bound `ad$p_bound()`. The MCSE
##       divides the variance by `S relESS`, with relESS the relative
##       by-chain ESS of the likelihood values, clipped to [1e-3, 1];
##       the bias is `-mcse^2 / 2`. The `_sdiv` columns are the same
##       pair with the divisor `S` (`mcse * sqrt(relESS)`,
##       `bias * relESS`). `rel_ess_truncgpd_brute` is the relESS.
##   `bias_jensen_truncgpd_brute_hybrid`,
##   `mcse_truncgpd_brute_hybrid`
##       the same GPD fit at the hybrid bound `min(physical, max_s
##       exp(ll_full_s))`. This is the audit's bias predictor and the
##       bias input of the moment-matching trigger. The bias predictor is sign- and rank-reliable; its
##       magnitude is looser at extreme k. `k_truncgpd_brute` is
##       the shared GPD shape.
##   `k_brute_mmraw`   `max(k_w, k_F)` of the iwmm call when MM fired,
##       the pre-MM `k_brute` when it did not. Same rule as
##       `k_psis_mm` in `R/est_mm.R`.
##   `bias_jensen_truncgpd_brute_mmraw`, `mcse_truncgpd_brute_mmraw`,
##   `k_truncgpd_brute_mmraw`
##       the truncGPD pair of the post-MM IS summand, `p_max = Inf`;
##       NA where MM did not run. Its relESS is that of the influence
##       series of the weighted (post-MM) estimate; `_sdiv` as above.
##
## THE MOMENT-MATCHING TRIGGER of `brute_mm`
##
##   MM is applied to a fold iff
##
##     |bias_jensen_truncgpd_brute_hybrid| > bias_gate  OR
##      k_brute                            > k_gate
##
##   with `bias_gate = k_gate = 1`, the default (relESS) bias column,
##   and the post-MM safety check
##   (`k_F <= loo_kf`). A trigger on `k_brute > 0.7` alone fires
##   too often: the truncGPD correction quantifies many `0.7 < k <= 1`
##   folds as safe. On 7 brms LOO cells x 100 reps, the trigger fires 17
##   times per rep instead of 26 (35 % fewer), with no material loss of
##   accuracy. Both true rescues (roaches_p, phase2a) still fire through
##   the bias condition.
##
##   SCOPE. On `pupil_sigma_group` MM is not usable: 0/20 folds pass
##   post-MM `kf <= 0.7`. The rule stays on for that cell, because a
##   method entry has no per-cell branch. On that cell the post-MM safety
##   check reverts every fold, which gives the same outcome. An audit that
##   needs the scope can apply it from the stored columns.

# ── Configuration ──────────────────────────────────────────────────────

## Bridge defaults. `tol` and `maxiter` control the Meng-Wong
## iteration; `gap_wide` and `gap_disjoint` are the Layer-1 overlap
## thresholds; `iter_drop_t_max` is the Layer-2 robust-mean window;
## `mcse_gate` is the MCSE threshold of the per-fold rescue (0.3).
## `ij_draws` keeps the per-draw vectors of the IJ terms
## ([.lb_ij_fold_terms()]); it needs `ij_mcse = TRUE`.
LB_BRIDGE_DEFAULTS <- list(tol = 1e-7, maxiter = 1000L,
                           gap_wide = 50, gap_disjoint = 500,
                           iter_drop_t_max = 3L,
                           mcse_gate = 0.3, ij_mcse = FALSE,
                           ij_draws = FALSE)

## The numbers of contiguous draw blocks of the MM block-shift records
## of `ij_draws` ([.lb_mm_batch_inputs()]): 1000 and 500 draws per block
## at S = 4000. Two block sizes let an analysis check how the part of
## the variance that comes from the shift changes with the block size.
LB_IJ_DRAWS_BATCHES <- c(4L, 8L)

## Brute-force defaults. `bias_gate` and `k_gate` are the two constants
## of the moment-matching trigger (see "THE MOMENT-MATCHING TRIGGER" in
## the file header). `loo_kf` is the
## post-MM safety check on the functional k; it is a default of this
## module and not a `brute_mm` registry parameter. `k_threshold`,
## `split` and `cov_transform` are the arguments passed to
## `iwmm::moment_match`.
##
## To force MM on every fold, pass `bias_gate = -1`: the absolute value
## of the predictor is never below 0. To suppress it, pass
## `bias_gate = Inf, k_gate = Inf`.
LB_BF_DEFAULTS <- list(bias_gate = 1, k_gate = 1, loo_kf = 0.7,
                       k_threshold = 0.5, split = c(TRUE, FALSE),
                       cov_transform = TRUE)

#' @noRd
.lb_bridge_config <- function(config)
  utils::modifyList(LB_BRIDGE_DEFAULTS, config %||% list())

#' @noRd
.lb_bf_config <- function(config)
  utils::modifyList(LB_BF_DEFAULTS, config %||% list())

# ── Shared fold intermediates ──────────────────────────────────────────

## The fold refit, through the memo. Every refit method uses the key
## `fold_refit_<fold>`, so all four methods of one fold share one refit.
#' @noRd
.lb_fold_refit <- function(ad, spec, fold, rep_id, sampling, memo) {
  spec <- resolve_model(spec)
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  memo_get(memo, sprintf("fold_refit_%d", as.integer(fold)),
           function() ad$fit_fold(spec, rep_id, fold, sampling, data))
}

## Held-out observation indices of the fold (one for LOO, the group for
## LOGO), through the same cached `data`.
#' @noRd
.lb_fold_obs <- function(ad, spec, fold, memo) {
  spec <- resolve_model(spec)
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  fold_obs(spec, data, fold)
}

## A bundle that can be evaluated at arbitrary unconstrained draws. The
## fixtures are draws-only (`fit = NULL`), so say which bundle is
## missing and why, instead of failing inside `ad$log_density()`.
#' @noRd
.lb_require_fit <- function(bundle, what, who, spec_id) {
  if (!is.null(bundle$fit)) return(invisible(TRUE))
  stop(sprintf(paste0("%s(%s): the %s bundle has no fit object. This method ",
                      "evaluates log_prob() at draws the sampler never saw, ",
                      "so a draws-only bundle (fixture, restored checkpoint) cannot ",
                      "run it. Refit the cell, or run the test on the cluster."),
               who, spec_id, what))
}

# ── Bridge core (pure) ─────────────────────────────────────────────────

## Schema-stable failure value of the bridge core.
#' @noRd
.lb_bridge_err <- function(msg, gap = NA_real_, tier_gap = NA_character_)
  list(elpd = NA_real_, mcse = NA_real_, mcse_lognormal = NA_real_,
       mcse_meand = NA_real_, dcheck_ratio = NA_real_,
       gap = gap, tier_gap = tier_gap,
       log_r = NA_real_, n_iter = 0L, converged = FALSE, error = msg,
       ess_numi = NA_real_, ess_deni = NA_real_, influence = NULL,
       n_drop_numi = NA_integer_, n_drop_deni = NA_integer_)

## The Meng-Wong-Schilling iterative bridge between two real posteriors.
##
## `l1` is `log[target / proposal]` at target (fold) draws and `l2` the
## same ratio at proposal (full-data) draws. The function does not use
## the origin of the two vectors, so the plain and the moment-matched
## component share it.
##
## The arithmetic is on the log scale (the form of bridgesampling's
## `.run.iterative.scheme()` without Brobdingnag):
##
##   log numi = (l2 - lstar) - log(s1 exp(l2 - lstar) + s2 r)
##   log deni =              - log(s1 exp(l1 - lstar) + s2 r)
##   log r    = log mean(numi) - log mean(deni)
##
## with `log(exp(a) + exp(b))` from `matrixStats::rowLogSumExps()` and
## the log means from `matrixStats::logSumExp()`. Nothing overflows or
## underflows, also at a large cross-density gap. `l2 = -Inf` is
## permitted: the target density is 0 at that proposal draw, and the draw
## adds 0 to the numerator mean. A run that does not converge within
## `maxiter` iterations gives `NA`: with a disjoint gap the draw sets do
## not overlap and the fixed point is not reached.
##
## Three more details:
##
##   * the mixing weights `s1`, `s2` are the two sides' ESS shares in
##     place of their draw counts; Meng and Wong (1996, Section 5)
##     conjecture these ESS-share weights to be optimal for dependent
##     draws;
##   * in the first `iter_drop_t_max` iterations an `NA` term is dropped,
##     after which it is an error (with finite input there is none);
##   * the MCSE uses the last iteration's `numi` / `deni` with a
##     two-sided ESS correction and the delta form
##     `sqrt(var_r / r^2)`; `mcse_lognormal` is the log-normal form
##     `sqrt(log(1 + var_r / r^2))`. Both read only relative variances,
##     so they are computed on `numi` / `deni` scaled by their maxima.
##
## MCSE form (`mcse_form`). The delta form divides by the expected
## derivative of the fixed-point equation `F(r) = mean(numi) - r
## mean(deni)`, which is `-mean(deni)`; this is `mcse_meand`. The
## sample derivative `d` (the `d` of [.lb_bridge_influence()]) gives the
## infinitesimal jackknife of the computed estimate. With
## `dcheck_ratio = d / -mean(deni)`,
##
##   dcheck_ratio = s2 mean(numi^2 / e2) / mean(deni)
##                + s1 mean(e1 deni^2) / mean(deni),
##   e1 = exp(l1 - lstar),  e2 = exp(l2 - lstar),
##
## and the `"d_check"` MCSE is `mcse_meand / dcheck_ratio`. Both terms
## are positive, so the ratio is positive. The two forms agree when the
## draw sets come from the two densities of the bridge ratio (then
## `dcheck_ratio` -> 1). The MCSE is the infinitesimal jackknife of the
## estimate with the ESS of each side that this function uses. A ratio
## that is not finite or not positive (a numerical failure) gives an NA
## MCSE; the bridge trust rule flags such a fold. `mcse_form = "mean_d"`
## reports `mcse_meand` always (the log marginal likelihood of
## `R/bridge_normal.R`).
##
## ESS. By default the ESS of each side is `posterior::ess_mean()` of the
## vector as one chain. `n_chains1 > 1` makes the target side (`l1`,
## `deni`) chain-aware: the vector is chain-major with `n_chains1`
## chains of equal length. `iid2 = TRUE` declares the proposal draws
## independent, so the ESS of `l2` and `numi` is their length (a fitted
## proposal that is sampled directly).
#' @noRd
.lb_bb_core <- function(l1, l2, cfg = list(), return_influence = FALSE,
                        n_chains1 = 1L, iid2 = FALSE,
                        mcse_form = c("d_check", "mean_d")) {
  mcse_form <- match.arg(mcse_form)
  cfg <- .lb_bridge_config(cfg)
  l1 <- as.numeric(l1)
  l2 <- as.numeric(l2)
  s_loo <- length(l1)
  s_full <- length(l2)
  if (!s_loo || !s_full) return(.lb_bridge_err("empty log-ratio vector"))
  if (any(!is.finite(l1)) || anyNA(l2) || any(l2 == Inf))
    return(.lb_bridge_err("non-finite log-ratio"))

  ## Cross-density overlap. A diagnostic only: the log-scale iteration
  ## is defined at any gap. `.lb_bridge_suspect()` flags `gap > gap_wide`.
  gap <- abs(stats::median(l1) - stats::median(l2))
  tier_gap <- if (gap > cfg$gap_disjoint) "disjoint"
              else if (gap > cfg$gap_wide) "wide" else "ok"

  n_ch1 <- as.integer(n_chains1)
  ess1_of <- function(x) .lb_bb_ess(x, n_ch1)
  ess2_of <- function(x) if (isTRUE(iid2)) length(x) else .lb_bb_ess(x, 1L)
  lstar <- stats::median(l1)
  ess_loo <- ess1_of(l1)
  ess_full <- ess2_of(l2)
  s1 <- ess_loo / (ess_loo + ess_full)
  s2 <- ess_full / (ess_loo + ess_full)

  ## The iteration on `lr = log r` (relative to `lstar`), from r = 1.
  log_s1 <- log(s1)
  log_s2 <- log(s2)
  l1c <- l1 - lstar
  l2c <- l2 - lstar
  lae <- function(a, b) matrixStats::rowLogSumExps(cbind(a, b))
  lmean <- function(x) matrixStats::logSumExp(x) - log(length(x))
  lr <- 0
  conv <- FALSE
  step <- NA_real_
  log_numi <- NULL
  log_deni <- NULL
  iter_used <- 0L
  n_drop_numi <- 0L
  n_drop_deni <- 0L
  for (t in seq_len(as.integer(cfg$maxiter))) {
    iter_used <- t
    log_numi <- l2c - lae(log_s1 + l2c, log_s2 + lr)
    log_deni <- -lae(log_s1 + l1c, log_s2 + lr)
    ok_numi <- !is.na(log_numi)
    ok_deni <- !is.na(log_deni)
    if (t <= as.integer(cfg$iter_drop_t_max)) {
      n_drop_numi <- n_drop_numi + sum(!ok_numi)
      n_drop_deni <- n_drop_deni + sum(!ok_deni)
      if (!any(ok_numi))
        return(.lb_bridge_err(sprintf("all numi NA at iter %d (n=%d)",
                                      t, length(log_numi)), gap, tier_gap))
      if (!any(ok_deni))
        return(.lb_bridge_err(sprintf("all deni NA at iter %d (n=%d)",
                                      t, length(log_deni)), gap, tier_gap))
      lr_new <- lmean(log_numi[ok_numi]) - lmean(log_deni[ok_deni])
    } else {
      if (any(!ok_numi) || any(!ok_deni))
        return(.lb_bridge_err(sprintf("NA numi/deni at iter %d", t),
                              gap, tier_gap))
      lr_new <- lmean(log_numi) - lmean(log_deni)
    }
    if (!is.finite(lr_new))
      return(.lb_bridge_err(sprintf("non-finite log r = %g at iter %d",
                                    lr_new, t), gap, tier_gap))
    step <- abs(lr_new - lr)
    lr <- lr_new
    if (step < cfg$tol) {
      conv <- TRUE
      break
    }
  }
  ## Without convergence the value is not an estimate. This occurs when
  ## the two draw sets do not overlap (a disjoint gap): the iteration
  ## then moves `log r` by a constant step at each iteration.
  if (!conv)
    return(.lb_bridge_err(sprintf(
      "not converged in %d iterations (last |d log r| = %.3g, gap %.1f nats)",
      as.integer(cfg$maxiter), step, gap), gap, tier_gap))
  log_r <- lr + lstar

  ## MCSE: delta method on r = mean(numi) / mean(deni), with the ESS
  ## correction applied to both sides:
  ##   var_r / r^2 = (mean(numi) / mean(deni) / r)^2 *
  ##                 (rel_var(numi) + rel_var(deni)) / n
  ## The first factor is 1 at the fixed point. The MCSE of log r is the
  ## delta form `sqrt(var_r / r^2)`. `mcse_lognormal` is the log-normal
  ## form `sqrt(log(1 + var_r / r^2))`, a variant column.
  numi_s <- exp(log_numi - max(log_numi))
  deni_s <- exp(log_deni - max(log_deni))
  ess_numi <- ess2_of(numi_s)
  ess_deni <- ess1_of(deni_s)
  rel_numi <- stats::var(numi_s) * length(numi_s) / ess_numi / mean(numi_s)^2
  rel_deni <- stats::var(deni_s) * length(deni_s) / ess_deni / mean(deni_s)^2
  log_ab <- lmean(log_numi) - lmean(log_deni)
  ## Each side's relative variance is divided by its own draw count.
  var_meand <- exp(2 * (log_ab - lr)) *
    (rel_numi / length(numi_s) + rel_deni / length(deni_s))
  if (!is.finite(var_meand) || var_meand < 0) var_meand <- NA_real_
  ## `dcheck_ratio` on the log scale (see the header), as a sum of two
  ## positive terms: `1 - s2 r deni = s1 e1 deni` per draw, so
  ##   dcheck_ratio = s2 mean(e2 g^2) / mean(deni)
  ##                + s1 mean(e1 deni^2) / mean(deni),
  ## with `g = 1 / (s1 e2 + s2 r)` and `e1 = exp(l1 - lstar)`. A draw with
  ## `l2 = -Inf` adds 0 to the first term.
  lb_bar <- lmean(log_deni)
  log_g2 <- -lae(log_s1 + l2c, log_s2 + lr)
  dcheck_ratio <- exp(log_s2 + lmean(l2c + 2 * log_g2) - lb_bar) +
    exp(log_s1 + lmean(l1c + 2 * log_deni) - lb_bar)
  var_logml <- .lb_bb_var_logml(var_meand, dcheck_ratio, mcse_form)
  var_lognormal <- log1p(var_logml)

  ## The influence terms need `numi`, `deni` and `r` on the linear scale.
  ## A side that underflows there (a very wide gap) gives no influence.
  influence <- NULL
  if (isTRUE(return_influence)) {
    numi <- exp(log_numi)
    deni <- exp(log_deni)
    if (mean(numi) > 0 && mean(deni) > 0)
      influence <- .lb_bridge_influence(numi, deni, l2, lstar, s1, s2,
                                        exp(lr), s_full, s_loo)
    ## The two log-ratio inputs, for the per-draw IJ record
    ## (`ij_draws`, [.lb_ij_fold_terms()]).
    if (!is.null(influence)) {
      influence$l1 <- l1
      influence$l2 <- l2
    }
  }

  list(elpd = -log_r, mcse = sqrt(var_logml),
       mcse_lognormal = sqrt(var_lognormal),
       mcse_meand = sqrt(var_meand),
       dcheck_ratio = if (is.finite(dcheck_ratio)) dcheck_ratio else NA_real_,
       gap = gap, tier_gap = tier_gap,
       log_r = log_r, n_iter = iter_used,
       converged = conv,
       error = NA_character_, ess_numi = ess_numi, ess_deni = ess_deni,
       influence = influence,
       n_drop_numi = as.integer(n_drop_numi),
       n_drop_deni = as.integer(n_drop_deni))
}

## The fold variance of `log r` that `.lb_bb_core()` reports: the
## expected-derivative variance for `mcse_form = "mean_d"`; for
## `"d_check"`, that variance divided by `dcheck_ratio^2`, and NA when
## the ratio is not finite or not positive.
#' @noRd
.lb_bb_var_logml <- function(var_meand, dcheck_ratio, mcse_form) {
  if (identical(mcse_form, "mean_d")) return(var_meand)
  if (isTRUE(is.finite(dcheck_ratio) && dcheck_ratio > 0))
    return(var_meand / dcheck_ratio^2)
  NA_real_
}

## ESS of one bridge side for `.lb_bb_core()`: `posterior::ess_mean()`
## of the vector, as one chain or as `n_chains` chain-major chains of
## equal length. Any failure or a non-positive value gives the length.
#' @noRd
.lb_bb_ess <- function(x, n_chains = 1L) {
  n <- length(x)
  arg <- if (n_chains > 1L && n %% n_chains == 0L) matrix(x, ncol = n_chains)
         else x
  v <- tryCatch(as.numeric(posterior::ess_mean(arg)), error = function(e) n)
  if (length(v) != 1L || !is.finite(v) || v <= 0) n else v
}

## Closed-form per-draw influence on `elpd_i` at the fixed point, by the
## implicit-function theorem on `F(r) = mean(a) - r mean(b) = 0`.
## `L2` is the shared (full-data) side and `L1` the refit side; both sum
## to zero. Returns NULL on any non-finite input, so it never blocks a
## fold.
#' @noRd
.lb_bridge_influence <- function(numi, deni, l2, lstar, s1, s2, r,
                                 s_full, s_loo) {
  tryCatch({
    if (!all(is.finite(numi)) || !all(is.finite(deni))) return(NULL)
    a_bar <- mean(numi)
    b_bar <- mean(deni)
    g <- 1 / (s1 * exp(l2 - lstar) + s2 * r)
    d <- -s2 * mean(numi * g) - b_bar + r * s2 * mean(deni * deni)
    if (!all(is.finite(g)) || !is.finite(d) || d >= 0) return(NULL)
    list(L2 = (numi - a_bar) / (r * d * s_full),
         L1 = -(deni - b_bar) / (d * s_loo))
  }, error = function(e) NULL)
}

## `.lb_ij_reff()` (the `ess_basic(x) / length(x)` of a chain-major
## influence series) is in `R/diagnostics.R`. The single definition is
## shared with [ij_total_mcse()], which computes the same quantity for
## the PSIS family.

#' Per-fold terms of the cell-total IJ MCSE of a bridge component
#'
#' The IJ cell total is not a per-fold scalar: the shared-side
#' influences of every fold must be summed per draw before they are
#' squared. Only that sum keeps the cross-fold covariance of the one
#' shared full-data draw set. So a fold contributes a length-S vector,
#' not a number, and the assembly is a rep-level step.
#'
#' This is the per-fold half:
#'
#' * `L2` the shared-side influence vector, length `S_full`, kept whole;
#' * `l1ss` the fold's refit-side sum of squares, already divided by the
#'   refit-side `r_eff`, which is a scalar because each fold has its own
#'   chains.
#'
#' The assembly step (`.lb_ij_total_from_terms()` in `R/worker.R`) must
#' do, per rep and per component:
#'
#' ```
#' psi    <- Reduce(`+`, lapply(terms, `[[`, "L2"))   # sum over folds
#' shared <- sum(psi^2) / reff(psi, n_chains_full)
#' refit  <- sum(vapply(terms, `[[`, numeric(1), "l1ss"))
#' mcse_cvbridge_ij <- sqrt(shared + refit)
#' ```
#'
#' and it must refuse a partial total: `n_fold_ij` has to equal the
#' cell's fold count, all folds must report the same `length(L2)`, and
#' every fold of the rep must have run in one task
#' (`METHOD_REGISTRY$cvbridge$needs` gains `"all_folds"` when
#' `config$ij_mcse = TRUE`). A total built from a subset is a plausible
#' number with no visible sign that it is wrong.
#'
#' With `draws = TRUE` the list also has the element `draws`, the
#' per-draw record of the fold: the log-ratio inputs `l1` (refit draws,
#' chain-major) and `l2` (full-fit draws, the index of `L2`) of
#' `.lb_bb_core()`, `n_chains_loo`, the MM shift `delta` when the
#' component has one, and the block-shift records `batch` of the MM
#' component: a list named `K<k>`, one [.lb_mm_batch_inputs()] result
#' per block count of `LB_IJ_DRAWS_BATCHES` (NULL for the plain
#' component). `l2` can hold `-Inf` (an MM draw on a parameter
#' boundary). The influences are not stored:
#' `.lb_bb_core(l1, l2, return_influence = TRUE)` with the default
#' configuration gives `L1` and `L2` again. `run_task()` writes these
#' records to the per-draw IJ sidecar ([ij_draws_sidecar_path()]). The
#' assembly reads `L2` and `l1ss` only.
#'
#' @param bridge one component of [.lb_bridge_fold()], i.e. a
#'   `.lb_bb_core()` result computed with `return_influence = TRUE`.
#' @param n_chains_loo chain count of the FOLD refit.
#' @param draws keep the per-draw record (`config$ij_draws`).
#' @return list with `L2` and `l1ss` (and `draws`), or `NULL` when the
#'   component has no influence (the bridge failed, or the influence was
#'   not requested).
#' @noRd
.lb_ij_fold_terms <- function(bridge, n_chains_loo = 4L, draws = FALSE) {
  inf <- bridge$influence %||% NULL
  if (is.null(inf) || is.null(inf$L1) || is.null(inf$L2)) return(NULL)
  r1 <- .lb_ij_reff(inf$L1, n_chains_loo)
  if (!is.finite(r1) || r1 <= 0) r1 <- 1
  out <- list(L2 = inf$L2, l1ss = sum(inf$L1^2) / r1)
  if (isTRUE(draws))
    out$draws <- list(l1 = inf$l1, l2 = inf$l2,
                      n_chains_loo = as.integer(n_chains_loo),
                      delta = bridge$delta, batch = bridge$batch)
  out
}

## The fold IJ MCSE of one bridge component (`mcse_<id>_ijfold`): the IJ
## total of a cell with this fold only, with the `r_eff` of each side by
## chains (`.lb_ij_reff()`), as the cell total uses it. `mcse_<id>`
## takes the ESS of each side as one chain (`.lb_bb_core()`); the two
## differ by the ESS only. The RSS of this column over folds is not the
## IJ cell total: it leaves out the cross-fold covariance of the shared
## side. NA without influences.
#' @noRd
.lb_ij_fold_mcse <- function(bridge, n_chains_loo, n_chains_full) {
  ft <- .lb_ij_fold_terms(bridge, n_chains_loo)
  if (is.null(ft)) return(NA_real_)
  r2 <- .lb_ij_reff(ft$L2, n_chains_full)
  if (!is.finite(r2) || r2 <= 0) r2 <- 1
  v <- ft$l1ss + sum(ft$L2^2) / r2
  if (is.finite(v) && v >= 0) sqrt(v) else NA_real_
}

# ── The mean moment-matching transform (pure) ──────────────────────────

## The "MM rescue" proposal: a pure translation of the full-data
## (proposal) draws onto the fold posterior's mean.
##
## An affine map preserves the normalizing constant, so the bridge still
## estimates `Z_full / Z_loo` and hence the same `elpd_i`; only the
## conditioning improves. `log|det J| = 0` for a translation, so the
## `mean` mode needs no Jacobian correction. A scaling or a full linear
## map would need one.
#' @noRd
.lb_mm_mean_transform <- function(upars_full, upars_loo) {
  if (ncol(upars_full) != ncol(upars_loo))
    stop(sprintf(paste0(".lb_mm_mean_transform: parameter dim mismatch ",
                        "(full=%d, fold=%d). The fold refit must keep every ",
                        "parameter of the full fit (the weights = 0 trick)."),
                 ncol(upars_full), ncol(upars_loo)))
  delta <- colMeans(upars_loo) - colMeans(upars_full)
  list(forward = function(u) sweep(u, 2L, delta, "+"),
       backward = function(u) sweep(u, 2L, delta, "-"),
       delta = delta, log_jac = 0,
       delta_norm = sqrt(sum(delta^2)), delta_max = max(abs(delta)))
}

# ── One fold's bridge run (plain + MM rescue, shared) ──────────────────

## Both bridge components in one pass, memoized per fold.
##
## `q22` and `q11` do not depend on the transform, so they are evaluated
## once and reused; only `q21` and `q12` are recomputed on the shifted
## draws. That is 6 `log_density()` passes per fold instead of 8, which
## is the reason both components run in one pass. With `ij_draws` the
## block-shift records add two passes per block count
## ([.lb_mm_batch_inputs()]).
#' @noRd
.lb_bridge_fold <- function(ad, spec, full, fold, cfg, rep_id, sampling, memo,
                            who = "est_cvbridge") {
  key <- sprintf("bridge_fold%s_ij%d_d%d", format(fold), isTRUE(cfg$ij_mcse),
                 isTRUE(cfg$ij_draws))
  memo_get(memo, key,
           function() .lb_bridge_fold_run(ad, spec, full, fold, cfg, rep_id,
                                          sampling, memo, who))
}

## The two transform-independent cross-evaluations, plus the closures
## the components need. Labels follow the bridgesampling layout with
## target = fold and proposal = full: `q11` is the target at target
## draws, `q22` the proposal at proposal draws.
#' @noRd
.lb_bridge_qs <- function(ad, full, fold_refit, who = "est_cvbridge",
                          spec_id = "?") {
  .lb_require_fit(full, "full-data", who, spec_id)
  .lb_require_fit(fold_refit, "fold", who, spec_id)
  upars_full <- ad$unconstrain(full)
  upars_loo <- ad$unconstrain(fold_refit)
  if (ncol(upars_full) != ncol(upars_loo))
    return(list(error = sprintf(
      "parameter dim mismatch: full=%d, fold=%d (use the weights = 0 trick)",
      ncol(upars_full), ncol(upars_loo))))
  lp_full <- function(u) as.numeric(ad$log_density(full, u))
  lp_loo <- function(u) as.numeric(ad$log_density(fold_refit, u))
  ## The MM translation can move a draw onto a parameter boundary, where
  ## Stan raises a domain exception and the whole-matrix call fails. Such
  ## a call is repeated row by row with the exception mapped to `-Inf`
  ## ([.lb_log_density_mm()], `R/est_mm.R`, the one definition of that
  ## mapping); in [.lb_bb_core()] such a draw adds 0 to the numerator
  ## mean (`l2 = -Inf`); a non-finite `l1` is an error. Any other error
  ## reaches the caller. The MM direction uses these two closures and the
  ## plain direction does not, so the plain numbers do not change.
  lp_mm <- function(bundle, u) {
    v <- tryCatch(as.numeric(ad$log_density(bundle, u)),
                  error = function(e) {
                    if (!grepl("Exception", conditionMessage(e), fixed = TRUE))
                      stop(e)
                    NULL
                  })
    if (!is.null(v)) return(v)
    lp <- .lb_log_density_mm(ad, bundle, u)
    lb_log("%s: %d of %d draws of the MM bridge direction are on a parameter boundary; their log density is -Inf",
           who, attr(lp, "n_inf"), length(lp))
    as.numeric(lp)
  }
  list(upars_full = upars_full, upars_loo = upars_loo,
       lp_full = lp_full, lp_loo = lp_loo,
       lp_full_mm = function(u) lp_mm(full, u),
       lp_loo_mm = function(u) lp_mm(fold_refit, u),
       q22 = lp_full(upars_full), q11 = lp_loo(upars_loo), error = NULL)
}

## The plain component: two more cross-evaluations on the original draws.
#' @noRd
.lb_bridge_arm_plain <- function(qs, cfg, return_influence = FALSE) {
  if (!is.null(qs$error)) return(.lb_bridge_err(qs$error))
  q21 <- qs$lp_loo(qs$upars_full)
  q12 <- qs$lp_full(qs$upars_loo)
  .lb_bb_core(qs$q11 - q12, q21 - qs$q22, cfg,
              return_influence = return_influence)
}

## The MM-mean component: the same two cross-evaluations on the shifted
## draws. `log_jac == 0` for a translation, so `q22` and `q11` are reused
## with no correction.
#' @noRd
.lb_bridge_arm_mm <- function(qs, cfg, return_influence = FALSE,
                              batches = integer(0)) {
  if (!is.null(qs$error)) return(.lb_bridge_err(qs$error))
  tr <- tryCatch(.lb_mm_mean_transform(qs$upars_full, qs$upars_loo),
                 error = function(e) NULL)
  if (is.null(tr)) return(.lb_bridge_err("MM transform (mean) failed"))
  q21_mm <- qs$lp_loo_mm(tr$forward(qs$upars_full))
  q12_mm <- qs$lp_full_mm(tr$backward(qs$upars_loo))
  r <- .lb_bb_core(qs$q11 - q12_mm, q21_mm - qs$q22, cfg,
                   return_influence = return_influence)
  r$delta_norm <- tr$delta_norm
  r$delta_max <- tr$delta_max
  r$delta <- tr$delta
  ## The block-shift records of `ij_draws`, one per block count, named
  ## `K<k>`. Only when the MM bridge has influences: without them the
  ## fold has no per-draw record. A failure gives a log line and no
  ## record for that block count; the estimate does not change.
  batches <- as.integer(batches)
  if (length(batches) && !is.null(r$influence)) {
    recs <- lapply(batches, function(k)
      tryCatch(.lb_mm_batch_inputs(qs, k), error = function(e) {
        lb_log("MM block-shift record K = %d not made: %s", k,
               conditionMessage(e))
        NULL
      }))
    names(recs) <- sprintf("K%d", batches)
    r$batch <- Filter(Negate(is.null), recs)
  }
  r
}

## Contiguous blocks of `1:n` of near-equal size, as a list of index
## vectors. The draws are chain-major, so a block holds consecutive
## draws of one chain or of two neighboring chains.
#' @noRd
.lb_draw_blocks <- function(n, K) {
  split(seq_len(n), ceiling(seq_len(n) * K / n))
}

## The inputs of the MM bridge with one shift per block of draws, for
## one block-shift record of `ij_draws`.
##
## The full-fit draws and the refit draws are each split into `K`
## contiguous blocks ([.lb_draw_blocks()]); block k of one side is paired
## with block k of the other side (the two fits are independent, so any
## one-to-one pairing is valid). Block k gets the shift `delta_k` from
## the means of block k of both sides, as [.lb_mm_mean_transform()]
## computes it from all draws. `l1` and `l2` are the log-ratio inputs of
## `.lb_bb_core()` with the shift of the block of each draw.
##
## Use. A bridge on block k alone (arm A) repeats the whole MM
## procedure, the shift included, on `m = S / K` draws. The same bridge
## on block k of the inputs with the full-sample shift (`draws$l1`,
## `draws$l2`; arm B) is its pair with an almost fixed shift (the
## full-sample shift also uses block k). Rules for the comparison:
##
##   * Center each arm at the mean of its own K block estimates, not at
##     the full-sample estimate: the block estimates have a bias of
##     order 1/m, and the bias of arm A is larger.
##   * The part of the variance that comes from the shift is of order
##     m^-2, the main variance of order m^-1. Scale the paired difference
##     of the two batch-means variances to the full sample with
##     `(1 / K)^2`, not `1 / K` (`m / S = 1 / K` on both sides, also
##     when the two sides have different draw counts). The two block
##     counts of `LB_IJ_DRAWS_BATCHES` let the analysis check this
##     slope.
##   * With K - 1 degrees of freedom per fold, pool the paired difference
##     over folds and reps.
##   * `l1` can hold `+Inf` and `l2` can hold `-Inf` (a shifted draw on a
##     parameter boundary). Drop a block that fails in either arm from
##     both arms, and count the drops.
##
## Cost: two more `log_density()` passes per block count.
#' @noRd
.lb_mm_batch_inputs <- function(qs, K) {
  n2 <- nrow(qs$upars_full)
  n1 <- nrow(qs$upars_loo)
  if (n1 < 2L * K || n2 < 2L * K)
    stop(sprintf("too few draws for %d blocks (full %d, fold %d)", K, n2, n1))
  b2 <- .lb_draw_blocks(n2, K)
  b1 <- .lb_draw_blocks(n1, K)
  q21 <- numeric(n2)
  q12 <- numeric(n1)
  delta <- matrix(NA_real_, K, ncol(qs$upars_full),
                  dimnames = list(NULL, colnames(qs$upars_full)))
  for (k in seq_len(K)) {
    u2 <- qs$upars_full[b2[[k]], , drop = FALSE]
    u1 <- qs$upars_loo[b1[[k]], , drop = FALSE]
    tr <- .lb_mm_mean_transform(u2, u1)
    delta[k, ] <- tr$delta
    q21[b2[[k]]] <- qs$lp_loo_mm(tr$forward(u2))
    q12[b1[[k]]] <- qs$lp_full_mm(tr$backward(u1))
  }
  list(K = as.integer(K), l1 = qs$q11 - q12, l2 = q21 - qs$q22,
       delta = delta, blocks_loo = as.integer(lengths(b1)),
       blocks_full = as.integer(lengths(b2)))
}

#' @noRd
.lb_bridge_fold_run <- function(ad, spec, full, fold, cfg, rep_id, sampling,
                                memo, who) {
  spec <- resolve_model(spec)
  fold_b <- .lb_fold_refit(ad, spec, fold, rep_id, sampling, memo)
  qs <- .lb_bridge_qs(ad, full, fold_b, who, spec$id)
  ## The influences are always computed: the fold IJ MCSE
  ## (`mcse_<id>_ijfold`) needs them, and the IJ cell total of
  ## `ij_mcse = TRUE` uses the same terms.
  ## `ij_draws` also makes the block-shift record of the MM component.
  batches <- if (isTRUE(cfg$ij_mcse) && isTRUE(cfg$ij_draws))
               LB_IJ_DRAWS_BATCHES else integer(0)
  list(bb = .lb_bridge_arm_plain(qs, cfg, TRUE),
       mm = .lb_bridge_arm_mm(qs, cfg, TRUE, batches = batches),
       n_chains_loo = .lb_n_chains(sampling, fold_b),
       n_chains_full = .lb_n_chains(sampling, full))
}

# ── The interface for `cvbridge_marg` (R/est_integrated.R) ────────────────
##
## `cvbridge_marg` is this estimator run on the marginal posteriors
## instead of the conditional ones, so `R/est_integrated.R` must not
## carry a second copy of the Meng-Wong iteration (two copies can become
## different). It calls these two wrappers directly (`R/est_integrated.R`,
## section "THE INTERFACE TO `R/est_bridge.R`"). They take bundles, not
## fold ids, so no refit and no memo is involved, and they run 4
## `log_density()` passes, not 6.
##
## `mm_mode` accepts `"mean"` only; see the file header.

#' @noRd
.lb_cvbridge_run <- function(full, fold_refit, ad, cfg = list()) {
  cfg <- .lb_bridge_config(cfg)
  .lb_bridge_arm_plain(.lb_bridge_qs(ad, full, fold_refit, ".lb_cvbridge_run"),
                       cfg)
}

#' @noRd
.lb_cvbridge_mmall_run <- function(full, fold_refit, ad, mm_mode = "mean",
                                  cfg = list()) {
  if (!identical(mm_mode, "mean"))
    stop(sprintf(paste0(".lb_cvbridge_mmall_run(): mm_mode \"%s\" is not ",
                        "implemented. The diag and cov proposals are left ",
                        "out because they are unstable at any ",
                        "affordable S; \"mean\" is the only rescue variant."), mm_mode))
  cfg <- .lb_bridge_config(cfg)
  .lb_bridge_arm_mm(.lb_bridge_qs(ad, full, fold_refit,
                                  ".lb_cvbridge_mmall_run"), cfg)
}

## The bridge trust rule on `{mcse_cvbridge, cross_density_gap}`, per
## fold: rescue to `elpd_cvbridge_mmall` when the plain bridge is not
## finite, or its MCSE is not finite (also an NA `d_check` MCSE, see
## [.lb_bb_core()]), or `mcse_cvbridge >= 0.3`, or
## `cross_density_gap > 50`. A Pareto-k predicate on the bridge tails is
## not part of it.
##
## It reads the plain component, because the rescue decision concerns
## the plain bridge and not the MM one.
#' @noRd
.lb_bridge_suspect <- function(bb, cfg) {
  e <- suppressWarnings(as.numeric(bb$elpd %||% NA_real_))
  m <- suppressWarnings(as.numeric(bb$mcse %||% NA_real_))
  g <- suppressWarnings(as.numeric(bb$gap %||% NA_real_))
  !isTRUE(is.finite(e)) || !isTRUE(is.finite(m)) ||
    isTRUE(m >= cfg$mcse_gate) || isTRUE(g > cfg$gap_wide)
}

# ── Brute force (pure parts) ───────────────────────────────────────────

## The MCSEs of this method.
##
## `mcse_brute` is the plain Monte-Carlo MCSE with `w_s = 1/S`, i.e.
## `.lb_mcse_log_mean_exp()`: the delta form with the `r_eff` of the
## influence series. `mcse_brute_lognormal` is its loo Eq. 6 variant
## (`form = "lognormal"`).
## `mcse_truncgpd_brute` is the Pareto-corrected one,
## [truncgpd_mcse()]; see [.lb_bf_truncgpd()]. The method emits both,
## because the moment-matching trigger of `brute_mm` uses the truncGPD
## pair.
##
## Both functions are in `R/diagnostics.R`, the one file of the package
## for a diagnostic or an MCSE.

## The truncGPD pair of one fold's held-out log-likelihood vector: the
## Pareto-corrected MCSE and the leading-order Jensen bias predictor, at
## two bounds from one GPD fit.
##
## * `p_max` is the family-specific physical bound, `ad$p_bound()`
##   (`brute_p_max()` in `R/diagnostics.R`).
## * `p_max_alt` is the hybrid bound `min(p_max, max_s exp(ll_full_s))`
##   ([.lb_hybrid_bound()]), NA when the full-fit log-likelihood is
##   missing.
##
## `r_eff` is the relESS of the summand ([.lb_truncgpd_rel_ess()]). The
## default fields (`mcse`, `bias`, `mcse_hybrid`, `bias_hybrid`) divide
## the variance by `S r_eff`; the `_sdiv` fields divide by `S`.
##
## The `_hybrid` pair is the one the audit and the moment-matching
## trigger of `brute_mm` read.
#' @noRd
.lb_bf_truncgpd <- function(log_lik, p_max = Inf, p_max_alt = NULL,
                            r_eff = 1, p_max_soft = FALSE) {
  na <- list(mcse = NA_real_, bias = NA_real_, k = NA_real_,
             mcse_hybrid = NA_real_, bias_hybrid = NA_real_,
             mcse_sdiv = NA_real_, bias_sdiv = NA_real_,
             mcse_hybrid_sdiv = NA_real_, bias_hybrid_sdiv = NA_real_,
             r_eff = as.numeric(r_eff))
  d <- tryCatch(truncgpd_mcse(log_lik, p_max = p_max, p_max_alt = p_max_alt,
                              p_max_soft = isTRUE(p_max_soft)),
                error = function(e) NULL)
  if (is.null(d)) return(na)
  ## One fit at `r_eff = 1` gives the `_sdiv` fields (divisor `S`). The
  ## default fields divide by `S r_eff`: [truncgpd_mcse()] scales every
  ## MCSE by `1 / sqrt(r_eff)` and every leading-order bias by
  ## `1 / r_eff`, so the rescale here is exact.
  r <- as.numeric(r_eff)
  m <- as.numeric(d$mcse_truncgpd)
  b <- as.numeric(d$bias_jensen_truncgpd)
  mh <- as.numeric(d$mcse_truncgpd_hybrid)
  bh <- as.numeric(d$bias_jensen_truncgpd_hybrid)
  list(mcse = m / sqrt(r), bias = b / r,
       k = as.numeric(d$k_truncgpd),
       mcse_hybrid = mh / sqrt(r), bias_hybrid = bh / r,
       mcse_sdiv = m, bias_sdiv = b,
       mcse_hybrid_sdiv = mh, bias_hybrid_sdiv = bh,
       r_eff = r)
}

## The two bounds of one fold. `p_max` is the adapter's physical bound
## of the held-out likelihood under the fold draws; `p_max_full` is
## `max_s exp(ll_full_s)`, the held-out likelihood at the full-data
## draws (LOGO: the group sum), through the memoized full-fit
## log-likelihood of `.lb_fold_log_lik()` (`R/est_psis.R`). Either
## failure is not an error: the fallbacks are `Inf` and NA. `p_max_soft`
## is TRUE for a finite estimated bound (attribute of the adapter's
## bound, [.lb_dup_fold_p_bound()]).
#' @noRd
.lb_bf_bounds <- function(ad, spec, bundle, obs, full, fold, memo, who) {
  raw <- if (is.function(ad$p_bound))
    tryCatch(suppressWarnings(ad$p_bound(bundle, obs)),
             error = function(e) Inf)
  else Inf
  p_max_soft <- isTRUE(attr(raw, "p_max_soft"))
  p_max <- tryCatch(suppressWarnings(as.numeric(raw)),
                    error = function(e) Inf)
  if (length(p_max) != 1L || is.na(p_max) || p_max <= 0) p_max <- Inf
  if (!is.finite(p_max)) p_max_soft <- FALSE
  p_max_full <- if (is.null(full)) NA_real_
  else tryCatch({
    f <- .lb_fold_log_lik(ad, spec, full, fold, memo, who = who)
    exp(max(as.numeric(f$log_lik)))
  }, error = function(e) NA_real_)
  list(p_max = p_max, p_max_full = p_max_full, p_max_soft = p_max_soft)
}

## One fold's brute-force quantities, memoized: `est_brute` and
## the moment-matching trigger of `est_brute_mm` both read them.
##
## `ad$log_lik_fold()` on the fold bundle is the whole estimator: one
## column for a LOO fold, the row sum over the group for a LOGO fold,
## which is the joint log score of the group.
##
## `full` is the full-data bundle; it supplies the full-data bound of the
## hybrid truncGPD pair. NULL (a probe script) leaves the `_hybrid` pair
## NA and the moment-matching trigger on its `k` condition only.
#' @noRd
.lb_bf_fold <- function(ad, spec, fold, rep_id, sampling, memo,
                        who = "est_brute", full = NULL) {
  memo_get(memo, sprintf("brute_fold%s", format(fold)),
           function() .lb_bf_fold_run(ad, spec, fold, rep_id, sampling, memo,
                                      who, full))
}

#' @noRd
.lb_bf_fold_run <- function(ad, spec, fold, rep_id, sampling, memo, who,
                            full = NULL) {
  spec <- resolve_model(spec)
  obs <- .lb_fold_obs(ad, spec, fold, memo)
  fold_b <- .lb_fold_refit(ad, spec, fold, rep_id, sampling, memo)
  ll <- fold_b$log_lik %||% ad$extract_log_lik(fold_b)
  if (is.null(ll))
    stop(sprintf(paste0("%s(%s): the fold-%s refit has no log_lik, so the ",
                        "held-out score cannot be evaluated."),
                 who, spec$id, format(fold)))
  ## Column-order guard. Every adapter holds a fold out by a zero weight,
  ## so a fold bundle keeps all N columns and column i is observation i.
  ## Then `ncol(ll)` is N, `length(train)` is N - |fold|, and this check
  ## cannot fire. It stops a fold rule that subsets the data. With such a
  ## rule the columns would index the training observations, `obs` would
  ## read a neighbor without an error, and the held-out observation would
  ## not be in the fit. An error is better than a plausible wrong number.
  train <- attr(fold_b$standata, "lb_train_idx")
  if (!is.null(train) && identical(ncol(ll), length(train)) && length(obs))
    stop(sprintf(paste0("%s(%s): the fold-%s refit dropped the held-out rows, ",
                        "so its log_lik has %d columns in TRAINING order and ",
                        "carries no score for observation(s) %s. This cell ",
                        "needs log_lik re-evaluated at the held-out row, ",
                        "through an adapter member; see R/adapter_stan.R ",
                        "\"ONE subset rule\"."),
                 who, spec$id, format(fold), ncol(ll),
                 paste(obs, collapse = ", ")))
  fold_b$log_lik <- ll
  ll_fold <- as.numeric(ad$log_lik_fold(fold_b, obs))
  n_chains <- .lb_n_chains(sampling, fold_b)
  bd <- .lb_bf_bounds(ad, spec, fold_b, obs, full, fold, memo, who)
  ## The bounds stay in the memoized result, so that the draws sidecar
  ## (`R/draws.R`) can store them with the draws.
  c(list(obs = obs, bundle = fold_b, log_lik = ll_fold, n_chains = n_chains,
         p_max = bd$p_max, p_max_full = bd$p_max_full,
         p_max_soft = bd$p_max_soft),
    .lb_bf_vector_stats(ll_fold, n_chains, p_max = bd$p_max,
                        p_max_full = bd$p_max_full,
                        p_max_soft = bd$p_max_soft))
}

## The brute-force estimate and its diagnostics from one held-out
## per-draw log-likelihood vector: `elpd = log mean_s exp(ll_s)`, its
## MCSE, the Pareto-k of the raw per-draw likelihood, and the truncGPD
## pair. `brute` and the integrated brute force share it; they
## differ only in which vector they pass.
##
## The two inputs of the moment-matching trigger of `brute_mm`: `k` is
## the Pareto-k of the raw per-draw likelihood, and the truncGPD pair.
## Both are columns of `brute`, and both are read by `est_brute_mm()`.
##
## The truncGPD MCSE divides the variance by `S relESS`, with relESS the
## relative by-chain ESS of the likelihood values
## ([.lb_truncgpd_rel_ess()]); the `_sdiv` fields divide by `S`.
##
## `p_max` and `p_max_full` are the two bounds of [.lb_bf_bounds()]; the
## defaults (`Inf`, NA) give the finite-sample `tau_M` cap and an NA
## `_hybrid` pair. `p_max_soft` marks an estimated `p_max`
## ([truncgpd_mcse()]).
#' @noRd
.lb_bf_vector_stats <- function(ll, n_chains = 1L, p_max = Inf,
                                p_max_full = NA_real_, p_max_soft = FALSE) {
  ll <- as.numeric(ll)
  k_bf <- .lb_pareto_k_lik(ll)
  ## A soft bound below the largest draw does not hold in this fold, so
  ## the hybrid bound is the full-data bound alone.
  l_max <- if (length(ll) && all(is.finite(ll))) max(ll) else NA_real_
  p_hyb <- if (isTRUE(p_max_soft) && .lb_bound_below_draw(p_max, l_max)) Inf
           else p_max
  ## A hard bound below the largest draw by more than rounding points to
  ## a wrong bound or a wrong log-likelihood; the log line names it.
  if (!isTRUE(p_max_soft) && .lb_bound_below_draw(p_max, l_max) &&
        l_max - log(p_max) > LB_HARD_BOUND_TOL_LOG)
    lb_log(paste0("[truncgpd] the hard bound %.6g is %.3g nat below the largest ",
                  "draw: check the bound or the log-likelihood"),
           p_max, l_max - log(p_max))
  tg <- .lb_bf_truncgpd(ll, p_max = p_max,
                        p_max_alt = .lb_hybrid_bound(p_hyb, p_max_full),
                        r_eff = .lb_truncgpd_rel_ess(ll, n_chains),
                        p_max_soft = p_max_soft)
  list(elpd = matrixStats::logSumExp(ll) - log(length(ll)),
       mcse = .lb_mcse_log_mean_exp(ll, n_chains),
       mcse_lognormal = .lb_mcse_log_mean_exp(ll, n_chains, form = "lognormal"),
       k = as.numeric(k_bf),
       mcse_truncgpd = tg$mcse, bias_truncgpd = tg$bias,
       k_truncgpd = tg$k,
       mcse_truncgpd_hybrid = tg$mcse_hybrid,
       bias_truncgpd_hybrid = tg$bias_hybrid,
       mcse_truncgpd_sdiv = tg$mcse_sdiv, bias_truncgpd_sdiv = tg$bias_sdiv,
       mcse_truncgpd_hybrid_sdiv = tg$mcse_hybrid_sdiv,
       bias_truncgpd_hybrid_sdiv = tg$bias_hybrid_sdiv,
       rel_ess = tg$r_eff)
}

# ── IWMM correction of the fold refit (brute_mm) ─────────────────

## iwmm's Pareto diagnostics: version 0.0.1 puts them under
## `$diagnostics`; other builds put them at the top level.
#' @noRd
.lb_iwmm_k <- function(res, field) {
  v <- res$diagnostics[[field]]
  if (is.null(v)) v <- res[[field]]
  if (is.null(v) || !length(v)) NA_real_ else as.numeric(v[1L])
}

## MCSE of the moment-matched expectation on the post-MM draws with
## iwmm's weights, PSIS-smoothed first. The smoothing makes it
## comparable with `loo::loo_moment_match`, which smooths; iwmm does
## not. A uniform-weight formula would ignore the post-MM tail.
##
## `form = "delta"` (the default) is [.lb_infl_mcse()]: the delta form
## with the `r_eff` of the influence series, clipped to `[1e-3, 1]`.
## `split = TRUE` (draws of the iwmm split step) sums the variance over
## the two halves of the draws ([.lb_split_infl_var()]). The `lognormal`
## form ignores `split`: its `r_eff` uses the chains of all draws.
## `form = "lognormal"` is loo Eq. 6 with the log-normal moment match and
## the `r_eff` of `log_g` ([.lb_dup_mcse_weighted_lme()]).
#' @noRd
.lb_mcse_iwmm <- function(res, log_lik_at, n_chains = 1L,
                          form = c("delta", "lognormal"), split = FALSE) {
  form <- match.arg(form)
  if (is.null(res$draws) || is.null(res$log_weights)) return(NA_real_)
  log_g <- tryCatch(as.numeric(log_lik_at(res$draws)), error = function(e) NULL)
  if (is.null(log_g) || length(log_g) != length(res$log_weights))
    return(NA_real_)
  log_w <- as.numeric(res$log_weights)
  ## `r_eff = 1` is the convention of this package (see the header of
  ## `R/diagnostics.R`). On a failure the MCSE uses the raw iwmm weights,
  ## which ignores the post-MM tail, so the fall back gets a log line.
  psis_obj <- tryCatch(suppressWarnings(loo::psis(log_w, r_eff = 1)),
                       error = function(e) {
                         lb_log(paste0("mcse_iwmm: PSIS smoothing of the ",
                                       "post-MM weights failed (%s); the MCSE ",
                                       "uses the raw weights"),
                                conditionMessage(e))
                         NULL
                       })
  if (!is.null(psis_obj)) {
    sm <- tryCatch(as.vector(stats::weights(psis_obj, log = TRUE,
                                            normalize = TRUE)),
                   error = function(e) NULL)
    if (!is.null(sm) && length(sm) == length(log_w)) log_w <- sm
  }
  ## Rescale the weights by their maximum before exp(): the normalized
  ## weights do not change when every value is multiplied by one
  ## constant. `.lb_dup_mcse_weighted_lme()` rescales `log_g` in the
  ## same way, which keeps exp() of a large LOGO group from underflow.
  if (anyNA(log_g) || any(log_g == Inf) || anyNA(log_w)) return(NA_real_)
  max_w <- max(log_w)
  if (!is.finite(max_w)) return(NA_real_)
  w <- exp(log_w - max_w)
  sum_w <- sum(w)
  if (!is.finite(sum_w) || sum_w <= 0) return(NA_real_)
  w <- w / sum_w
  n_ch <- as.integer(n_chains)
  if (is.na(n_ch)) n_ch <- 1L
  ## Both forms are shared with `.lb_mcse_log_mean_exp()`
  ## (`R/diagnostics.R`); the weights are the difference.
  if (identical(form, "lognormal"))
    return(.lb_dup_mcse_weighted_lme(log_g, w = w, n_chains = n_ch))
  if (n_ch < 1L || length(log_g) %% n_ch != 0L) n_ch <- 1L
  .lb_infl_mcse(log_g, w = w, n_chains = n_ch, split = split)$mcse
}

## The iwmm call itself, on prepared inputs: expectation-only moment
## matching, `log_expectation_fun = TRUE`, and the split sequence: try
## `split = TRUE` first, then `split = FALSE`, and accept the first
## finite positive expectation. Returns `list(res, split, error)`.
## `split` is TRUE when the accepted result comes from `split = TRUE`:
## then rows 1..floor(S/2) of `res$draws` come from one transformation
## and the other rows from another.
#' @noRd
.lb_iwmm_run <- function(upars, log_prob_prop, log_lik_at, cfg) {
  ## A missing `iwmm` is a configuration defect, not a per-fold MM
  ## failure, so it stops the task. A per-fold "failed" would make
  ## `brute_mm` report the plain value on every fold, so a whole
  ## sweep could run without moment matching and still pass its smoke
  ## tests. `lb_load_dev_deps()` loads the checkout at
  ## `lb_config()$iwmm_dir`.
  if (!requireNamespace("iwmm", quietly = TRUE))
    stop(paste0("brute_mm needs the `iwmm` package and it is not ",
                "available. Load it with lb_load_dev_deps() from ",
                "lb_config()$iwmm_dir (IWMM_DIR), and copy the same ",
                "checkout to the cluster."), call. = FALSE)
  err <- NA_character_
  res <- NULL
  split_used <- FALSE
  for (sp in cfg$split) {
    r <- tryCatch(
      iwmm::moment_match(
        upars,
        log_prob_prop_fun = log_prob_prop,
        expectation_fun = function(draws, ...)
          matrix(as.numeric(log_lik_at(draws)), ncol = 1L),
        log_expectation_fun = TRUE,
        k_threshold = cfg$k_threshold,
        cov_transform = isTRUE(cfg$cov_transform),
        split = isTRUE(sp)),
      error = function(e) {
        err <<- conditionMessage(e)
        NULL
      })
    if (!is.null(r) && !is.null(r$expectation) && is.finite(r$expectation) &&
          r$expectation > 0) {
      res <- r
      split_used <- isTRUE(sp)
      break
    }
  }
  if (is.null(res))
    return(list(res = NULL, split = FALSE,
                error = if (is.na(err))
                          "moment_match returned a non-finite expectation"
                        else err))
  list(res = res, split = split_used, error = NA_character_)
}

## The moment-matching trigger of `brute_mm`, per fold. See "THE
## MOMENT-MATCHING TRIGGER" in the file header for the evidence and the
## scope.
##
##   fire  <=>  |bias_jensen_truncgpd_brute_hybrid| > bias_gate
##              OR  k_brute > k_gate
##
## `base` is a [.lb_bf_fold()] result, so both inputs are the values the
## `brute` columns report; an audit can re-threshold from them
## without a re-run. A non-finite input contributes FALSE on its own
## side. The `k > 1` condition escalates extreme-tail folds independently
## of the predictor, and the predictor keeps moderate-k folds out of MM.
## So a missing input must not count as "fire". A fold where both are NA
## does not fire, and the method reports the plain `brute` value, as the
## passthrough always does.
##
## The bias input is the hybrid-bound predictor
## (`bias_jensen_truncgpd_brute_hybrid`), the default column: its MCSE
## divides by `S relESS`, not by `S` (the `_sdiv` column).
#' @noRd
.lb_bf_mm_trigger <- function(base, cfg) {
  b <- suppressWarnings(as.numeric(base$bias_truncgpd_hybrid %||% NA_real_))
  k <- suppressWarnings(as.numeric(base$k %||% NA_real_))
  isTRUE(is.finite(b) && abs(b) > cfg$bias_gate) ||
    isTRUE(is.finite(k) && k > cfg$k_gate)
}

## One fold's IWMM correction, memoized per (fold, MM configuration).
##
## Returns
##   status "not_fired" | "fired" | "failed"
##   base   the plain brute-force quantities of the fold
##   mm     list(elpd, mcse, mcse_lognormal, and the post-MM truncGPD
##          pair), NULL unless "fired"
##   k_w, k_F  post-MM iwmm diagnostics, NA unless "fired"
#' @noRd
.lb_bf_mm_fold <- function(ad, spec, fold, cfg, rep_id, sampling, memo,
                           who = "est_brute_mm", full = NULL) {
  key <- sprintf("brute_mm_fold%s_b%s_g%s_k%.6f", format(fold),
                 format(as.numeric(cfg$bias_gate)),
                 format(as.numeric(cfg$k_gate)),
                 as.numeric(cfg$k_threshold))
  memo_get(memo, key,
           function() .lb_bf_mm_fold_run(ad, spec, fold, cfg, rep_id, sampling,
                                         memo, who, full))
}

#' @noRd
.lb_bf_mm_fold_run <- function(ad, spec, fold, cfg, rep_id, sampling, memo,
                               who, full = NULL) {
  spec <- resolve_model(spec)
  base <- .lb_bf_fold(ad, spec, fold, rep_id, sampling, memo, who, full)
  out <- list(status = "not_fired", base = base, mm = NULL,
              k_w = NA_real_, k_F = NA_real_, error = NA_character_)
  ## Safe folds pass through with no iwmm call. A fold is safe when the
  ## moment-matching trigger does not fire: the truncGPD Jensen bias predictor is small and the
  ## raw summand's Pareto-k is not extreme.
  if (!.lb_bf_mm_trigger(base, cfg)) return(out)

  .lb_require_fit(base$bundle, sprintf("fold %s", format(fold)), who, spec$id)
  upars <- ad$unconstrain(base$bundle)
  ## The proposal is the fold posterior, so both the log density and the
  ## log-likelihood closure are built on the fold refit.
  ll_at <- .lb_log_lik_upars_fun(ad, spec, base$bundle, base$obs)
  run <- .lb_iwmm_run(upars,
                      function(draws, ...) as.numeric(ad$log_density(base$bundle,
                                                                     draws)),
                      ll_at, cfg)
  if (is.null(run$res)) {
    lb_log("%s(%s) fold %s: moment matching failed: %s", who, spec$id,
           format(fold), run$error)
    out$status <- "failed"
    out$error <- run$error
    return(out)
  }
  res <- run$res
  out$status <- "fired"
  out$k_w <- .lb_iwmm_k(res, "pareto_k")
  out$k_F <- .lb_iwmm_k(res, "pareto_kf")
  ## The post-MM log-likelihood is evaluated once: on a brms cell each call
  ## constrains every draw. The MCSE and the truncGPD pair share it.
  ll_mm <- tryCatch(as.numeric(ll_at(res$draws)), error = function(e) NULL)
  ll_at_mm <- if (is.null(ll_mm)) ll_at else function(draws) ll_mm
  ## The truncGPD pair of the post-MM IS summand `w_s p(y | theta'_s)`,
  ## i.e. `log_weights + log_lik` at the post-MM draws, with `p_max = Inf`
  ## and no hybrid bound: the weight has no upper bound. Its relESS is
  ## that of the influence series of the weighted estimate (the iwmm
  ## weights and the post-MM log-likelihood), by halves after the split
  ## step.
  tg_mm <- if (!is.null(ll_mm) && length(ll_mm) == length(res$log_weights))
    .lb_bf_truncgpd(as.numeric(res$log_weights) + ll_mm,
                    r_eff = .lb_truncgpd_rel_ess(
                      ll_mm, base$n_chains,
                      log_w = as.numeric(res$log_weights),
                      split = isTRUE(run$split)))
  else .lb_bf_truncgpd(numeric(0), r_eff = NA_real_)
  out$mm <- list(elpd = log(as.numeric(res$expectation)),
                 mcse = .lb_mcse_iwmm(res, ll_at_mm, base$n_chains,
                                      split = isTRUE(run$split)),
                 mcse_lognormal = .lb_mcse_iwmm(res, ll_at_mm, base$n_chains,
                                                form = "lognormal"),
                 mcse_truncgpd = tg_mm$mcse, bias_truncgpd = tg_mm$bias,
                 mcse_truncgpd_sdiv = tg_mm$mcse_sdiv,
                 bias_truncgpd_sdiv = tg_mm$bias_sdiv,
                 k_truncgpd = tg_mm$k, rel_ess = tg_mm$r_eff)
  out
}

## The escalation decision of `brute_mm`:
## trigger, then check that the post-MM Pareto-k is at most `loo_kf`.
##
##   use_mm  <=>  the trigger fires  AND  k_F <= loo_kf
##
## The safety part is the only part this function evaluates, because
## `r$status == "fired"` already means that the trigger fired
## ([.lb_bf_mm_trigger()]).
##
## Without the safety check, MM over-corrects roaches by about -13 nat:
## on those folds the trigger fires and `k_F` stays at 1.31 to 3.81, so
## with the check every fold reverts.
#' @noRd
.lb_bf_mm_applied <- function(r, cfg) {
  if (!identical(r$status, "fired")) return(FALSE)
  kf <- suppressWarnings(as.numeric(r$k_F))
  isTRUE(is.finite(kf) && kf <= cfg$loo_kf)
}

## The reported diagnostic: `max(k_w, k_F)` when MM ran, the pre-MM
## `k_brute` when it did not. The maximum is [.lb_mm_kmax()] of
## `R/est_mm.R`, the one definition of that pair, and it is NA-tolerant.
#' @noRd
.lb_bf_mm_reported_k <- function(r) {
  if (!identical(r$status, "fired")) return(as.numeric(r$base$k))
  .lb_mm_kmax(r$k_w, r$k_F)
}

# ── Estimators ─────────────────────────────────────────────────────────

## CV bridge sampling between the full-data posterior (the proposal) and
## the fold posterior (the target). The bridge estimates
## `r = Z_fold / Z_full`, and
## `elpd_i = -log r = log Z_full - log Z_fold = log p(y_fold | y_-fold)`.
##
## `gap_cvbridge` is the cross-density gap in nats, not a Pareto-k; see
## the file header.
##
## `config$ij_mcse = TRUE` attaches the per-fold IJ terms of both bridge
## components, and of the `cvbridge_mm` composite, as the `"ij_terms"`
## attribute of the returned list ([.lb_ij_fold_terms()] documents the
## assembly). The columns are
## unchanged: the IJ cell total cannot be a per-fold scalar, because a
## fold contributes a length-S influence vector that the rep-level step
## sums per draw before squaring.
##
## [bind_method_rows()] collects the attribute. It puts the per-method
## terms on the bound row as `attr(row, "ij_terms")`, so the worker reads
## them after binding instead of before. `as.data.frame()` and `rbind()`
## drop attributes, so the attribute must be collected explicitly.
#' @noRd
est_cvbridge <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  cfg <- .lb_bridge_config(config)
  r <- .lb_bridge_fold(ad, spec, full, fold, cfg, rep_id, sampling, memo,
                       who = "est_cvbridge")
  out <- .lb_assert_columns(list(
    elpd_cvbridge = as.numeric(r$bb$elpd),
    mcse_cvbridge = as.numeric(r$bb$mcse),
    mcse_cvbridge_lognormal = as.numeric(r$bb$mcse_lognormal %||% NA_real_),
    gap_cvbridge = as.numeric(r$bb$gap),
    dcheck_ratio_cvbridge = as.numeric(r$bb$dcheck_ratio %||% NA_real_),
    mcse_cvbridge_ijfold = .lb_ij_fold_mcse(r$bb, r$n_chains_loo,
                                            r$n_chains_full)),
    "cvbridge")
  if (isTRUE(cfg$ij_mcse)) {
    ## `ij_draws`: the two components keep the per-draw record; the
    ## composite is a copy of one of them, so its copy drops it.
    keep <- isTRUE(cfg$ij_draws)
    t_bb <- .lb_ij_fold_terms(r$bb, r$n_chains_loo, draws = keep)
    t_mm <- .lb_ij_fold_terms(r$mm, r$n_chains_loo, draws = keep)
    ## The `cvbridge_mm` composite takes, per fold, the terms of the
    ## component that [.lb_bridge_suspect()] selects, and the `rescued`
    ## field records that choice. The choice equals the
    ## `mm_cvbridge_mmall_applied` flag of [est_cvbridge_mmall()] only
    ## when both methods run with the same `mcse_gate` and `gap_wide`,
    ## so a reader compares `rescued` with its own selection before it
    ## uses the rep-level total (`.lb_sidecar_rescue_match()`,
    ## `R/audit.R`).
    rescued <- .lb_bridge_suspect(r$bb, cfg)
    t_sel <- if (rescued) t_mm else t_bb
    if (!is.null(t_sel)) {
      t_sel$rescued <- rescued
      t_sel$draws <- NULL
    }
    attr(out, "ij_terms") <- list(cvbridge = t_bb, cvbridge_mmall = t_mm,
                                  cvbridge_mm = t_sel)
  }
  out
}

## The MM rescue: the same bridge, with the proposal draws translated
## onto the fold posterior's mean.
##
## `mm_cvbridge_mmall_applied` is the per-fold rescue decision
## ([.lb_bridge_suspect()]), evaluated on the plain component. It is TRUE
## when the plain bridge is untrustworthy, which is when the `cvbridge_mm`
## composite takes this method's value. The MM value is reported in
## `elpd_cvbridge_mmall` whether or not the rescue fired, because both
## components are also scored as separate methods.
#' @noRd
est_cvbridge_mmall <- function(ad, spec, full, fold, config, rep_id, sampling,
                                memo) {
  cfg <- .lb_bridge_config(config)
  r <- .lb_bridge_fold(ad, spec, full, fold, cfg, rep_id, sampling, memo,
                       who = "est_cvbridge_mmall")
  .lb_assert_columns(list(
    elpd_cvbridge_mmall = as.numeric(r$mm$elpd),
    mcse_cvbridge_mmall = as.numeric(r$mm$mcse),
    mcse_cvbridge_mmall_lognormal =
      as.numeric(r$mm$mcse_lognormal %||% NA_real_),
    gap_cvbridge_mmall = as.numeric(r$mm$gap),
    dcheck_ratio_cvbridge_mmall = as.numeric(r$mm$dcheck_ratio %||% NA_real_),
    mcse_cvbridge_mmall_ijfold = .lb_ij_fold_mcse(r$mm, r$n_chains_loo,
                                                  r$n_chains_full),
    mm_cvbridge_mmall_applied = .lb_bridge_suspect(r$bb, cfg)), "cvbridge_mmall")
}

## Exact CV by refitting: the held-out score under the fold posterior,
## `elpd = log mean_s exp(log p(y_fold | theta_s))`, by direct Monte
## Carlo on the refit draws. This is a comparator, never a reference.
##
## `mcse_brute` is the delta-form MCSE with uniform weights, and
## `mcse_brute_lognormal` its loo Eq. 6 variant.
## `k_brute` and the `*_truncgpd_brute` and `*_truncgpd_brute_hybrid`
## columns are the tail diagnostics of the same vector; the `_sdiv`
## columns are the truncGPD pair with the divisor `S`. The
## moment-matching trigger of `brute_mm` reads `k_brute` and
## `bias_jensen_truncgpd_brute_hybrid`.
## The frame stores them because the audit can apply another threshold
## only to a diagnostic that is in the frame.
#' @noRd
est_brute <- function(ad, spec, full, fold, config, rep_id, sampling,
                            memo) {
  r <- .lb_bf_fold(ad, spec, fold, rep_id, sampling, memo,
                   who = "est_brute", full = full)
  .lb_assert_columns(list(
    elpd_brute = as.numeric(r$elpd),
    mcse_brute = as.numeric(r$mcse),
    mcse_brute_lognormal = as.numeric(r$mcse_lognormal),
    k_brute = as.numeric(r$k),
    bias_jensen_truncgpd_brute = as.numeric(r$bias_truncgpd),
    bias_jensen_truncgpd_brute_sdiv = as.numeric(r$bias_truncgpd_sdiv),
    mcse_truncgpd_brute = as.numeric(r$mcse_truncgpd),
    mcse_truncgpd_brute_sdiv = as.numeric(r$mcse_truncgpd_sdiv),
    bias_jensen_truncgpd_brute_hybrid = as.numeric(r$bias_truncgpd_hybrid),
    bias_jensen_truncgpd_brute_hybrid_sdiv =
      as.numeric(r$bias_truncgpd_hybrid_sdiv),
    mcse_truncgpd_brute_hybrid = as.numeric(r$mcse_truncgpd_hybrid),
    mcse_truncgpd_brute_hybrid_sdiv = as.numeric(r$mcse_truncgpd_hybrid_sdiv),
    k_truncgpd_brute = as.numeric(r$k_truncgpd),
    rel_ess_truncgpd_brute = as.numeric(r$rel_ess)),
    "brute")
}

## The fold refit plus an IWMM correction, triggered by the
## moment-matching trigger ([.lb_bf_mm_trigger()]) and kept only when the post-MM check passes
## ([.lb_bf_mm_applied()]). A fold that does not fire is a passthrough:
## the values are the plain brute-force ones, with no iwmm call.
##
## `*_brute_mm` is the checked result. `*_brute_mmraw` is the MM value
## on every fold where the trigger fired, without the check: the audit
## scores it as the derived row `brute_mmraw`.
#' @noRd
est_brute_mm <- function(ad, spec, full, fold, config, rep_id, sampling,
                         memo) {
  cfg <- .lb_bf_config(config)
  r <- .lb_bf_mm_fold(ad, spec, fold, cfg, rep_id, sampling, memo,
                      who = "est_brute_mm", full = full)
  fired <- identical(r$status, "fired")
  applied <- .lb_bf_mm_applied(r, cfg)
  base <- list(elpd = r$base$elpd, mcse = r$base$mcse,
               mcse_lognormal = r$base$mcse_lognormal)
  use <- if (fired) r$mm else base
  chk <- if (applied) r$mm else base
  ## The post-MM truncGPD pair exists only where MM ran; elsewhere it is
  ## NA. The audit composes the passthrough folds from the `brute`
  ## columns.
  na_if_not <- function(x) if (fired) as.numeric(x %||% NA_real_) else NA_real_
  .lb_assert_columns(list(
    elpd_brute_mm = as.numeric(chk$elpd),
    mcse_brute_mm = as.numeric(chk$mcse),
    mcse_brute_mm_lognormal = as.numeric(chk$mcse_lognormal %||% NA_real_),
    k_brute_mm = if (applied) .lb_bf_mm_reported_k(r) else as.numeric(r$base$k),
    mm_brute_mm_applied = applied,
    elpd_brute_mmraw = as.numeric(use$elpd),
    mcse_brute_mmraw = as.numeric(use$mcse),
    mcse_brute_mmraw_lognormal = as.numeric(use$mcse_lognormal %||% NA_real_),
    k_brute_mmraw = .lb_bf_mm_reported_k(r),
    bias_jensen_truncgpd_brute_mmraw = na_if_not(r$mm$bias_truncgpd),
    bias_jensen_truncgpd_brute_mmraw_sdiv = na_if_not(r$mm$bias_truncgpd_sdiv),
    mcse_truncgpd_brute_mmraw = na_if_not(r$mm$mcse_truncgpd),
    mcse_truncgpd_brute_mmraw_sdiv = na_if_not(r$mm$mcse_truncgpd_sdiv),
    k_truncgpd_brute_mmraw = na_if_not(r$mm$k_truncgpd),
    rel_ess_truncgpd_brute_mmraw = na_if_not(r$mm$rel_ess)), "brute_mm")
}
