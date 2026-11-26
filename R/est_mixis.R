## est_mixis.R --- mixture importance sampling: `mixis` and `mixis_bal`.
##
## WHAT THE ESTIMATOR IS
##
## One extra MCMC run per rep, against the mixture proposal
##
##   q_mix(theta) ∝ p(theta | y) * sum_j alpha_j / p(y_j | theta)
##
## (Silva and Zanella 2024). The fit is the adapter's `fit_mixture()`
## (`R/adapter.R`). It is a rep-level fit, so the process cache
## `.lb_rep_fit()` (`R/adapter_integrated.R`, slot `mix:<cell>`) shares
## it, and the per-fold memo does not; see `.lb_mixis_fit()`. From the
## per-fold log-likelihood matrix `ll` of this fit, the whole cell is a
## closed form, with `alpha_j = 1` for `mixis`:
##
##   l_common[s] = logSumExp_j(log_alpha_j - ll[s, j])          # log m_s
##   log_w[s, i] = log_alpha_i - ll[s, i] - l_common[s]         # log v_{s,i}
##   elpd_i      = log_alpha_i + logSumExp_s(-l_common)
##                             - logSumExp_s(log_w[, i])
##
## The estimator is the self-normalized ratio `log E[u] - log E[v_i]`,
## `u_s = 1 / m_s`. The two terms are large and cancel almost exactly
## (`sum_i v_{s,i} = 1` per draw). Do not estimate the normalizing
## constant separately: it breaks the cancellation and inflates the
## cell-total MCSE 15 to 20 times.
##
## THE TWO PARETO-k COLUMNS
##
## `k_mixis` is per fold: the Pareto-k of the fold's own weights
## `v[, i]`. `k_mixis_common` is per rep: the Pareto-k of the common-u
## weights `u_s = 1 / m_s`, which every fold of the rep shares. It is a
## scalar repeated on every fold row of the rep, computed once per
## (memo, method). The mixture fit is per rep, so a per-fold
## recomputation would give the same number at `n_folds` times the cost.
## Both are `pareto_khat(., r_eff = 1, tail = "right")` on the raw
## weights ([pareto_k()]).
##
## The audit `%flag` for `mixis` is
## `max(k_mixis, k_mixis_common) > 0.7`. `k_mixis` is only a supporting
## diagnostic: the per-fold `v` weights are bounded on the simplex, so
## their variance is finite by construction. `k_mixis` measures the
## position relative to saturation, not a tail index. The reported trust
## diagnostic is `k_mixis_common` alone. `k_mixis` stays inside the
## `%flag` composite, which is why both are columns.
##
## The estimator applies no PSIS smoothing and no truncation.
## `elpd_mixis` comes from the raw `log_w`; the Pareto-k is a diagnostic
## of those raw weights, not a smoothing step. This is the one structural
## difference from `est_psis.R`. The reason: the simplex property bounds
## the weights of the mixture proposal, so the PSIS tail correction has
## nothing to correct.
##
## LOO AND LOGO. The closed form is the same for both fold kinds; only
## the fold matrix differs. For LOGO it is the group-summed conditional
## log-likelihood: `log_lik_g_cond[g]` is `sum_{i in group g} log_lik[i]` in
## every `<cell>_group_wm.stan`, so the package builds the fold matrix
## once with `ad$log_lik_fold()` and one code path serves both fold
## kinds.
##
## THE BALANCED VARIANT (`mixis_bal`, `config$balanced = TRUE`)
##
## `alpha_j = exp(e_j - max e)`, with `e_j` the per-fold PSIS elpd of the
## pilot on the full-fit posterior. The pilot needs no extra fit.
## Balancing equalizes the per-component contribution at the modes of the
## respective LOO posteriors and restores the common-term IS-ESS.
##
## `mixis_bal` is a second mixture fit and not a reweighting. `alpha`
## enters the Stan target (`alpha_make_stan()`:
## `log_sum_exp(log(mixis_alpha) - log_lik)`), so `q_mix^(balanced)` is a
## different posterior and the `alpha = 1` mixture draws cannot give
## `mixis_bal`. Hence the second cache slot `mix_bal:<cell>` (memo key
## `"mixture_fit_bal"` when a caller injects one) and the second
## `fit_mixture()` call.
##
## The closed form above takes `log_alpha` as an argument and reduces
## exactly to the `alpha = 1` case, so one implementation serves both
## methods.
##
## The columns of `mixis_bal` are the same quantities as for `mixis`,
## computed on the balanced fit: the MCSE of `.lb_mixis_mcse()` on
## `(l_common_alpha, v_alpha)`, the Pareto-k of `v_alpha[, i]`, and the
## common-u Pareto-k of
## `u_alpha = exp(-(l_common_alpha - min(l_common_alpha)))`. The last one
## is the realized common-u tail of the balanced mixture's own draws. All
## three generalize the standard formulas without a new assumption: the
## `log alpha_i` shift is a constant, so it leaves the influence function
## unchanged. For `alpha = 1` they reduce to the `mixis` columns exactly.
##
## THE CELL-TOTAL MCSE. `mcse_<id>_total` is the joint per-rep
## cell-total MCSE ([mixis_total_mcse()], `R/diagnostics.R`), a per-rep
## scalar repeated on every fold row. The audit reads it with
## `mcse_cell_total = TRUE` and must not quadrature-sum it over folds:
## that inflates the value by `sqrt(n_folds)`.
##
## THE JENSEN BIAS PREDICTOR
##
## `bias_jensen_<id>` is the per-fold plug-in term of `v[, i]` plus the
## per-fold common-u term ([mixis_jensen_bias()], `R/diagnostics.R`). Its
## fold sum is the cell-total bias predictor.

# ── Configuration ──────────────────────────────────────────────────────

## `balanced` is the method identity and not a caller option:
## `METHOD_REGISTRY$mixis$config` declares `FALSE` and
## `METHOD_REGISTRY$mixis_bal$config` declares `TRUE`. Only the registry
## sets the method configuration.
LB_MIXIS_DEFAULTS <- list(balanced = FALSE)

#' @noRd
.lb_mixis_config <- function(config) utils::modifyList(LB_MIXIS_DEFAULTS,
                                                       config %||% list())

# ── Pure arithmetic ────────────────────────────────────────────────────

## The three sums of the closed form, for one mixture fit.
##
## `ll` is the S x n_folds matrix of the fold log-likelihood under the
## mixture posterior; `log_alpha` is `NULL` (standard mixis) or one log weight
## per fold. Returns the common term, the log weights and the per-fold
## elpd. `logSumExp` cancels the `1 / S` of both means.
#' @noRd
.lb_mixis_terms <- function(ll, log_alpha = NULL) {
  ll <- as.matrix(ll)
  nf <- ncol(ll)
  if (nf == 0L || nrow(ll) == 0L)
    stop(".lb_mixis_terms: the mixture log-lik matrix is empty")
  log_alpha <- if (is.null(log_alpha)) rep(0, nf) else as.numeric(log_alpha)
  if (length(log_alpha) != nf)
    stop(sprintf(".lb_mixis_terms: log_alpha has %d entries, the matrix has %d folds",
                 length(log_alpha), nf))
  ## `tilted[s, j] = log_alpha_j - ll[s, j]`; with `log_alpha = 0` it is
  ## `-ll`.
  tilted <- sweep(-ll, 2L, log_alpha, "+")
  l_common <- matrixStats::rowLogSumExps(tilted)
  ## `matrix - vector` recycles down the columns, so this subtracts
  ## `l_common[s]` from row `s` of every column.
  log_w <- tilted - l_common
  elpd <- log_alpha + matrixStats::logSumExp(-l_common) -
    matrixStats::colLogSumExps(log_w)
  ## Degeneracy guard. A mixture fit can have draws at which one
  ## observation's likelihood vanishes. In the exact MixIS target
  ## `p(theta | y) sum_j 1 / p(y_j | theta)` such a draw has the
  ## density of the leave-j-out posterior, so the fit can visit it. In
  ## the program form `sum(log_lik) + log_sum_exp(-log_lik)`, one
  ## log-likelihood near -1e19 rounds away the other terms; the target
  ## then has a false mode there, and a chain that reaches it stays.
  ## The `mixis_term()` form does not have this rounding (USER_GUIDE.md
  ## §5.4).
  ## At such draws `l_common` can reach ~1e84, and the ratio
  ## `logSumExp(-l_common) - colLogSumExps(log_w)` cancels to exactly 0
  ## for most folds and to a value near -1e84 for the rest. Every `k` is
  ## NA, and an average over folds gives a large spurious bias.
  ## The result of the subtraction keeps about `eps * max|l_common|` nat
  ## of precision. Above 1e10 that is worse than 1e-6 nat, so no fold of
  ## the rep is reliable. The whole rep is then NA, never a plausible
  ## wrong number. A check for a non-finite `l_common` alone does not
  ## catch this case. Normal cells stay far below the bound (`l_common`
  ## <= ~1150 on roaches).
  degenerate <- !all(is.finite(l_common)) ||
    max(abs(l_common)) > LB_MIXIS_LCOMMON_MAX
  if (degenerate) elpd[] <- NA_real_
  elpd[!is.finite(elpd)] <- NA_real_
  list(l_common = l_common, log_w = log_w, elpd = as.numeric(elpd),
       degenerate = degenerate)
}

## Above this `max|l_common|` the closed form has lost its precision; see
## the degeneracy guard in `.lb_mixis_terms()`.
LB_MIXIS_LCOMMON_MAX <- 1e10

## Balanced alpha from a per-fold PSIS pilot: `exp(e - max e)`, with
## `na.rm = TRUE` in the max.
#' @noRd
.lb_mixis_balanced_alpha <- function(e_pilot) {
  e <- as.numeric(e_pilot)
  if (!length(e) || all(is.na(e)))
    stop(".lb_mixis_balanced_alpha: the PSIS pilot produced no finite elpd")
  exp(e - max(e, na.rm = TRUE))
}

## ESS of every column of the influence matrix, with the MCMC
## autocorrelation. Chain-stacked layout (chain 1's rows first).
#' @noRd
.lb_mixis_ess_cols <- function(H, n_chains) {
  s_draws <- nrow(H)
  nf <- ncol(H)
  tryCatch({
    if (n_chains > 1L) {
      arr <- array(H, dim = c(s_draws %/% n_chains, n_chains, nf))
      as.numeric(posterior::summarise_draws(posterior::as_draws_array(arr),
                                            "ess_mean")$ess_mean)
    } else {
      apply(H, 2L, posterior::ess_mean)
    }
  }, error = function(e) {
    lb_log("est_mixis: ESS failed (%s); falling back to the nominal S",
           conditionMessage(e))
    rep(s_draws, nf)
  })
}

## Per-fold MCSE of `elpd_i = log(mean u) - log(mean v_i)`.
##
## The delta method on the per-draw influence function
##   H[s, i] = (u_s - mean u) / mean u - (v_{s,i} - mean v_i) / mean v_i
## with `Var(elpd_i) = var(H[, i]) / ESS(H[, i])`. The ESS correction is
## necessary: without it the MCSE understates the within-rep
## variability by `sqrt(S / ESS)`, measured at 3 to 7 times on roaches.
##
## Two details:
##
## 1. `u` is computed as `exp(-(l_common - min(l_common)))`. The
##    unshifted `exp(-l_common)` underflows to 0 for every draw once
##    `l_common > 745` and then gives an all-NA MCSE column
##    (`l_common in [732, 1150]` on roaches). The shift preserves the
##    value exactly: `u` enters only as `(u - mean u) / mean u`, which
##    is invariant under `u -> c * u`.
## 2. A draw count not divisible by `n_chains` falls back to one chain
##    instead of raising.
#' @noRd
.lb_mixis_mcse <- function(l_common, v, n_chains = 1L) {
  v <- as.matrix(v)
  s_draws <- nrow(v)
  nf <- ncol(v)
  l_common <- as.numeric(l_common)
  if (length(l_common) != s_draws)
    stop(sprintf(".lb_mixis_mcse: l_common has %d entries, the weights have %d draws",
                 length(l_common), s_draws))
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (!length(n_ch) || is.na(n_ch) || n_ch < 1L || s_draws %% n_ch != 0L)
    n_ch <- 1L
  if (any(!is.finite(l_common))) return(rep(NA_real_, nf))
  u <- exp(-(l_common - min(l_common)))
  mean_u <- mean(u)
  mean_v <- colMeans(v)
  if (!is.finite(mean_u) || mean_u <= 0) return(rep(NA_real_, nf))
  infl_u <- (u - mean_u) / mean_u
  infl_v <- sweep(v, 2L, mean_v, "/") - 1
  h <- -infl_v + infl_u
  var_h <- matrixStats::colVars(h)
  ess_h <- .lb_mixis_ess_cols(h, n_ch)
  ess_h[!is.finite(ess_h) | ess_h <= 0] <- NA_real_
  mcse <- sqrt(var_h / ess_h)
  mcse[!is.finite(mean_v) | mean_v <= 0] <- NA_real_
  as.numeric(mcse)
}

## Pareto-k of the common-u weights, `u_s = 1 / m_s`. One scalar per rep.
##
## `pareto_khat(u, r_eff = 1, tail = "right")` on the raw `u`, which is
## the package convention ([pareto_k()], `R/diagnostics.R`).
##
## `u` carries the same `min(l_common)` shift as `.lb_mixis_mcse()`. The
## shift preserves the value here too: the Pareto-k of the upper tail is
## invariant under `u -> c u` for `c > 0`. Without the shift the
## diagnostic is NA on roaches, the cell that needs it (underflow, see
## `.lb_mixis_mcse()`).
#' @noRd
.lb_mixis_k_common <- function(l_common) {
  l_common <- as.numeric(l_common)
  if (!length(l_common) || any(!is.finite(l_common))) return(NA_real_)
  u <- exp(-(l_common - min(l_common)))
  if (any(!is.finite(u))) return(NA_real_)
  pareto_k(u)
}

## The two ESS values of the common weight `u_s = 1 / m_s`, one pair per
## rep. They go into the fit-diagnostic sidecar
## ([fitdiag_sidecar_path()]), not into a column.
##
## `ess_u_mcmc` is `posterior::ess_mean()` over the chains of `u`: the
## autocorrelation-corrected draw count behind `mean(u)`. The draws are
## chain-stacked (chain 1's rows first), so the S x 1 vector reshapes to
## `(S / n_chains) x n_chains`. A draw count not divisible by
## `n_chains` gives NA: the chain boundaries are unknown, and a
## single-chain value would understate the autocorrelation without
## saying so. The Kish ESS does not use the chains and stays.
##
## `ess_u_kish` is `1 / sum(w^2)` with `w = u / sum(u)`: the
## importance-sampling ESS of the same weights. It is computed in log
## space (`exp(-logSumExp(2 * log w))`), so it needs no finite
## `exp(-l_common)`.
##
## Both are invariant under `u -> c u`, so the shift by `max(-l_common)`
## preserves them. `l_common` holds the `log alpha` shift in the
## balanced case, so the balanced variant reports the ESS of the weights
## it uses.
#' @noRd
.lb_mixis_ess_u <- function(l_common, n_chains = 1L) {
  na <- list(ess_u_mcmc = NA_real_, ess_u_kish = NA_real_)
  l_common <- as.numeric(l_common)
  s_draws <- length(l_common)
  if (!s_draws || any(!is.finite(l_common))) return(na)
  nl <- -l_common
  log_w <- nl - matrixStats::logSumExp(nl)
  kish <- exp(-matrixStats::logSumExp(2 * log_w))
  u <- exp(nl - max(nl))
  n_ch <- suppressWarnings(as.integer(n_chains))
  if (length(n_ch) != 1L || is.na(n_ch) || n_ch < 1L) n_ch <- 1L
  if (s_draws %% n_ch != 0L)
    return(list(ess_u_mcmc = NA_real_,
                ess_u_kish = if (is.finite(kish)) kish else NA_real_))
  mcmc <- suppressWarnings(tryCatch(
    as.numeric(posterior::ess_mean(matrix(u, nrow = s_draws %/% n_ch,
                                          ncol = n_ch))),
    error = function(e) NA_real_))
  list(ess_u_mcmc = if (length(mcmc) == 1L && is.finite(mcmc)) mcmc
                    else NA_real_,
       ess_u_kish = if (is.finite(kish)) kish else NA_real_)
}

## The registry id of a MixIS variant, from its configuration. It is the
## memo-key suffix logic of `.lb_mixis_core()` under the registry name,
## so the sidecar reports the ids the sweep asked for.
#' @noRd
.lb_mixis_method_id <- function(cfg)
  paste0("mixis", if (isTRUE(cfg$balanced)) "_bal" else "",
         .lb_mixis_int_suffix(cfg))

## The sidecar record of one variant: the method id and the two ESS
## values. A degenerate rep reports NA, as every other diagnostic of
## that rep does. A failure gives NA and a log line, never an error: the
## sidecar must not fail a task.
#' @noRd
.lb_mixis_ess_u_record <- function(id, l_common, n_chains, degenerate, who) {
  na <- list(ess_u_mcmc = NA_real_, ess_u_kish = NA_real_)
  if (isTRUE(degenerate)) return(c(list(method = id), na))
  out <- tryCatch(.lb_mixis_ess_u(l_common, n_chains),
                  error = function(e) {
                    lb_log("%s: the common-u ESS failed (%s); reporting NA",
                           who, conditionMessage(e))
                    na
                  })
  c(list(method = id), out)
}

# ── The fold matrix of one bundle ──────────────────────────────────────

## S x n_folds matrix of the fold log-likelihood. LOO: the `log_lik`
## matrix itself, one column per observation. LOGO: the group sums, i.e.
## the `log_lik_g_cond` that the `_wm.stan` programs emit. This function
## rebuilds them through `ad$log_lik_fold()`, so the package has one
## definition of a fold term.
#' @noRd
.lb_mixis_fold_matrix <- function(ad, spec, bundle, data, who, what) {
  ll <- bundle$log_lik %||% ad$extract_log_lik(bundle)
  if (is.null(ll))
    stop(sprintf(paste0("%s(%s): the %s bundle has no log_lik, so the mixture ",
                        "weights cannot be built."),
                 who, spec$id, what))
  bundle$log_lik <- ll
  nf <- n_folds(spec, data)
  if (identical(spec$fold_kind, "loo")) {
    if (ncol(ll) != nf)
      stop(sprintf("%s(%s): the %s log_lik has %d columns, the cell has %d folds",
                   who, spec$id, what, ncol(ll), nf))
    out <- as.matrix(ll)
    dimnames(out) <- NULL
    return(out)
  }
  out <- vapply(seq_len(nf),
                function(f) ad$log_lik_fold(bundle, fold_obs(spec, data, f)),
                numeric(nrow(ll)))
  dimnames(out) <- NULL
  out
}

# ── The per-rep intermediate ───────────────────────────────────────────

## The whole cell in one object: mixis is a cell-level closed form, not a
## per-fold one, because `l_common` sums over every fold. One evaluation
## serves every fold of the rep, so it is memoized per method (the
## standard and the balanced mixture are two different fits).
#' @noRd
.lb_mixis_core <- function(ad, spec, full, cfg, rep_id, sampling, memo, who) {
  key <- paste0(if (isTRUE(cfg$balanced)) "mixis_core_bal" else "mixis_core",
                .lb_mixis_int_suffix(cfg))
  memo_get(memo, key,
           function() .lb_mixis_core_run(ad, spec, full, cfg, rep_id,
                                         sampling, memo, who))
}

## The mixture bundle. The error message of a failure states the cause:
## this method needs a second MCMC run, and the full fit cannot replace
## it.
##
## The fit is rep-level, so it is in the process cache. One
## `fit_mixture()` call serves every fold of the rep. The `.lb_rep_fit()`
## cache of [clear_rep_fit_cache()] (`R/adapter_integrated.R`) holds it
## in slot `mix:<cell>` or `mix_bal:<cell>`, keyed by
## `(rep_id, sampling)`. `fit_marginal(fold = NULL)` and `fit_intpsis()`
## use the same cache. A memo entry is per fold (`R/memo.R`), so a
## per-fold memo would refit the mixture on every fold. The derived
## per-fold intermediates (`mixis_core*`, `psis_pilot_elpd`,
## `mixis_k_common*`) stay in the memo.
##
## A memo entry under the same key has priority when it exists. This is
## the documented injection point: a test or a caller outside
## `run_task()` puts a ready mixture bundle in the memo and no fit runs.
#' @noRd
.lb_mixis_fit <- function(ad, spec, cfg, rep_id, sampling, data, alpha, memo,
                          who) {
  bal <- isTRUE(cfg$balanced)
  key <- if (bal) "mixture_fit_bal" else "mixture_fit"
  slot <- sprintf("%s:%s", if (bal) "mix_bal" else "mix", spec$id)
  explain <- function(reason)
    sprintf(paste0("%s(%s): this method needs the mixture-proposal fit. The memo ",
                   "has no \"%s\" entry and fit_mixture() failed: %s. The ",
                   "full-data fit is a DIFFERENT posterior and cannot replace ",
                   "it; either let the worker fit the mixture, or put a mixture ",
                   "bundle in the memo under \"%s\"."),
            who, spec$id, key, reason, key)
  fit_once <- function() {
    if (!is.function(ad$fit_mixture))
      stop(explain("the adapter has no fit_mixture() member"), call. = FALSE)
    tryCatch(ad$fit_mixture(spec, rep_id, sampling, data, alpha),
             error = function(e) stop(explain(conditionMessage(e)),
                                      call. = FALSE))
  }
  bundle <- if (memo_has(memo, key))
              memo_get(memo, key, fit_once)
            else
              .lb_rep_fit(slot,
                          sprintf("%d|%s", as.integer(rep_id),
                                  paste(unlist(sampling), collapse = ",")),
                          fit_once)
  if (is.null(bundle))
    stop(sprintf(paste0("%s(%s): the mixture fit for slot \"%s\" (memo key ",
                        "\"%s\") holds NULL. %s needs the mixture-proposal fit; ",
                        "the full-data fit is a different posterior and cannot ",
                        "replace it."),
                 who, spec$id, slot, key, who))
  bundle
}

## The alpha of the importance weights must be the alpha of the Stan
## target that produced the draws; otherwise the weights use another
## mixture density than the one sampled. The per-rep cache slot of the
## fit is keyed by `(rep_id, sampling)`, not by alpha, and alpha comes
## from the full fit of the current task. A fit cached by an earlier
## task of the same rep therefore matches only when the full fit is
## reproduced exactly. On a mismatch the cached fit is dropped (a retry
## refits it) and the task stops. A bundle without a recorded alpha
## (put in the memo by a caller) is taken as it is.
#' @noRd
.lb_mixis_check_alpha <- function(mix, alpha, spec, rep_id, who) {
  fit_alpha <- mix$meta$alpha
  if (is.null(alpha) || is.null(fit_alpha)) return(invisible(TRUE))
  a <- as.numeric(alpha)
  b <- as.numeric(fit_alpha)
  same <- length(a) == length(b) &&
    all(is.finite(a) & is.finite(b) & abs(a - b) <= 1e-10 * pmax(abs(a), abs(b)))
  if (same) return(invisible(TRUE))
  slot <- sprintf("mix_bal:%s", spec$id)
  if (exists(slot, envir = .lb_rep_fit_cache, inherits = FALSE))
    rm(list = slot, envir = .lb_rep_fit_cache)
  stop(sprintf(paste0("%s(%s) rep %d: the balanced mixture fit was made with another ",
                      "alpha than the alpha of the importance weights (%d vs %d ",
                      "entries; largest relative difference %.3g). The cached fit is ",
                      "dropped, so a retry refits it."),
               who, spec$id, as.integer(rep_id), length(b), length(a),
               if (length(a) == length(b))
                 max(abs(a - b) / pmax(abs(a), abs(b), .Machine$double.xmin))
               else NA_real_),
       call. = FALSE)
}

#' @noRd
.lb_mixis_core_run <- function(ad, spec, full, cfg, rep_id, sampling, memo,
                               who) {
  spec <- resolve_model(spec)
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  nf <- n_folds(spec, data)
  alpha <- NULL
  log_alpha <- NULL
  if (isTRUE(cfg$balanced)) {
    ## Alpha needs no extra fit: the pilot is PSIS on the full-fit
    ## posterior, which `est_psis` also computes.
    e_pilot <- memo_get(memo, "psis_pilot_elpd", function() {
      ll_full <- .lb_mixis_fold_matrix(ad, spec, full, data, who, "full-fit")
      ## Only `elpd` is read, and it does not depend on `n_chains`.
      as.numeric(psis_elpd_fold(ll_full, n_chains = 1L)$elpd)
    })
    alpha <- .lb_mixis_balanced_alpha(e_pilot)
    log_alpha <- log(alpha)
  }
  mix <- .lb_mixis_fit(ad, spec, cfg, rep_id, sampling, data, alpha, memo, who)
  .lb_mixis_check_alpha(mix, alpha, spec, rep_id, who)
  ## Integrated MixIS (`mixis_int_*`): the same mixture fit, but the fold
  ## matrix is the integrated log-likelihood of the cell's integrate-loo
  ## program, evaluated on the mixture draws. Integrating the group
  ## effects out of the conditional mixture target gives exactly the
  ## integrated mixture target, so no extra MCMC run is needed. With
  ## `theta` the global parameters and `b` the group effects: on a LOGO
  ## cell the term of group g is `M_g(theta) = p(y_g | theta)`; on a LOO
  ## cell the term of observation n in group g is
  ## `p(y_n | y_{g\n}, theta)`, which the integrate-loo program of a LOO
  ## cell reports. Integrating `b` out of
  ## `p(theta, b | y) / p(y_n | b_g, theta)` gives
  ## `p(theta | y) / p(y_n | y_{g\n}, theta)`.
  ##
  ## `int_mode = "la_isc"` (`mixis_int_la_isc`, `mixis_bal_int_la_isc`)
  ## is the same construction with the ISC shell in place of the
  ## integrate-loo program: the fold matrix is the per-draw corrected
  ## Laplace marginal of the mixture draws (`R/est_isc.R`). It is not an
  ## `integration_resolve()` mode, so it has its own branch here and its
  ## own memo key.
  ##
  ## The seed is the seed of the mixture fit whose draws the pass
  ## corrects, from [.lb_mixture_seed()]: the `"mix"` seed for the
  ## standard mixture and the offset seed for the balanced one. So a
  ## re-run of the rep reproduces the fit and the Cranley-Patterson
  ## shifts together. `debias = "log"`: the closed form reads `log M_g`
  ## itself, as `psis_int_la_isc` does.
  ll_mix <- if (is.null(cfg$int_mode))
              .lb_mixis_fold_matrix(ad, spec, mix, data, who, "mixture")
            else if (identical(cfg$int_mode, LB_MIXIS_INT_ISC))
              .lb_isc_gq_bundle(ad, spec, mix, cfg, memo,
                                if (isTRUE(cfg$balanced)) "isc_log_lik_mix_bal"
                                else "isc_log_lik_mix",
                                .lb_mixture_seed(spec, rep_id, cfg$balanced),
                                debias = "log", who = who,
                                bundle_kind = if (isTRUE(cfg$balanced))
                                  "balanced mixture fit"
                                else "standard mixture fit")
            else
              .lb_int_gq_bundle(ad, spec, mix, cfg$int_mode, memo,
                                if (isTRUE(cfg$balanced)) "int_gq_mix_bal"
                                else "int_gq_mix")
  if (ncol(ll_mix) != nf)
    stop(sprintf("%s(%s): the mixture fold matrix has %d columns, the cell has %d folds",
                 who, spec$id, ncol(ll_mix), nf))
  terms <- .lb_mixis_terms(ll_mix, log_alpha)
  v <- exp(terms$log_w)
  ## The chain count of the mixture fit, not of the full fit: every
  ## autocorrelation correction here is on `q_mix` draws.
  n_chains <- .lb_n_chains(sampling, mix)
  ## The per-rep common-u Pareto-k. The key is method-specific, because
  ## the standard and the balanced mixture are two different fits, and it
  ## is a memo key rather than a local so that the value is computed once
  ## per (memo, method) whatever calls it.
  k_key <- paste0(if (isTRUE(cfg$balanced)) "mixis_k_common_bal" else "mixis_k_common",
                  .lb_mixis_int_suffix(cfg))
  k_common <- memo_get(memo, k_key,
                       function() .lb_mixis_k_common(terms$l_common))
  ## The two common-u ESS values of this variant, for the fit-diagnostic
  ## sidecar that the worker writes ([fitdiag_sidecar_path()]). The key
  ## carries no fold id, so `memo_purge_fold()` keeps it and the value
  ## is computed once per (memo, method).
  ess_key <- paste0(if (isTRUE(cfg$balanced)) "mixis_ess_u_bal"
                    else "mixis_ess_u",
                    .lb_mixis_int_suffix(cfg))
  memo_get(memo, ess_key,
           function() .lb_mixis_ess_u_record(.lb_mixis_method_id(cfg),
                                             terms$l_common, n_chains,
                                             terms$degenerate, who))
  ## A degenerate rep (`.lb_mixis_terms()` guard) reports NA everywhere:
  ## the elpd is already NA, and an MCSE or a Pareto-k computed from the
  ## same lost-precision weights would be another plausible wrong
  ## number. The audit counts a fold with NA `k` as flagged, so the
  ## failure shows in `%flag` / `diag_OK` and not as a bias.
  if (isTRUE(terms$degenerate)) {
    lb_log("%s(%s) rep %d: the mixture is DEGENERATE (max|l_common| = %.3g > %.0g); every fold of this rep is NA",
           who, spec$id, as.integer(rep_id), max(abs(terms$l_common)),
           LB_MIXIS_LCOMMON_MAX)
    return(list(n_folds = nf, elpd = rep(NA_real_, nf),
                mcse = rep(NA_real_, nf), mcse_total = NA_real_,
                k = rep(NA_real_, nf), k_common = NA_real_,
                bias = rep(NA_real_, nf), alpha = alpha))
  }
  list(n_folds = nf,
       elpd = terms$elpd,
       mcse = .lb_mixis_mcse(terms$l_common, v, n_chains),
       ## The per-fold Jensen bias predictor: the plug-in term of
       ## `v[, i]` plus the per-fold common-u term,
       ## [mixis_jensen_bias()] (`R/diagnostics.R`). Its fold sum is the
       ## cell-total bias predictor of every MixIS variant. NA, never
       ## an error: it is a diagnostic.
       bias = tryCatch(mixis_jensen_bias(v, terms$l_common, n_chains)$bias,
                       error = function(e) {
                         lb_log("%s: the Jensen bias predictor failed (%s); reporting NA",
                                who, conditionMessage(e))
                         rep(NA_real_, nf)
                       }),
       ## The joint per-rep cell-total MCSE ([mixis_total_mcse()],
       ## `R/diagnostics.R`). It is computed here, once per rep, because
       ## the core is the cell-level object; the column repeats it on
       ## every fold row. The per-fold RSS understates it by up to 3
       ## times. NA, never an error: it is a diagnostic.
       mcse_total = tryCatch(mixis_total_mcse(terms$l_common, v, n_chains),
                             error = function(e) {
                               lb_log("%s: the joint cell-total MCSE failed (%s); reporting NA",
                                      who, conditionMessage(e))
                               NA_real_
                             }),
       ## `pareto_k()` is the package convention (`r_eff = 1`,
       ## `tail = "right"`, on the raw weights), see `R/diagnostics.R`.
       k = vapply(seq_len(nf), function(i) pareto_k(v[, i]), numeric(1)),
       k_common = as.numeric(k_common),
       alpha = alpha)
}

## Fold id -> column of the per-rep vectors.
#' @noRd
.lb_mixis_fold_index <- function(spec, fold, nf, who) {
  i <- suppressWarnings(as.integer(fold))
  if (is.na(i) || i < 1L || i > nf)
    stop(sprintf("%s(%s): fold %s outside 1:%d", who, spec$id %||% "?",
                 paste(format(fold), collapse = " "), nf))
  i
}

## Three per-fold values plus two per-rep scalars: the common-u
## Pareto-k and the joint cell-total MCSE. Each scalar is the same
## number on every fold row of the rep.
#' @noRd
.lb_mixis_columns <- function(core, spec, fold, id, who) {
  i <- .lb_mixis_fold_index(spec, fold, core$n_folds, who)
  out <- list(as.numeric(core$elpd[i]), as.numeric(core$mcse[i]),
              as.numeric(core$k[i]), as.numeric(core$k_common),
              as.numeric(core$mcse_total),
              as.numeric((core$bias %||% rep(NA_real_, core$n_folds))[i]))
  names(out) <- sprintf(c("elpd_%s", "mcse_%s", "k_%s", "k_%s_common",
                          "mcse_%s_total", "bias_jensen_%s"), id)
  .lb_assert_columns(out, id)
}

# ── Estimators ─────────────────────────────────────────────────────────

## Standard mixture IS, `alpha_j = 1`.
#' @noRd
est_mixis <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  cfg <- .lb_mixis_config(config)
  if (isTRUE(cfg$balanced))
    stop(paste0("est_mixis(): config$balanced is TRUE. The balanced-alpha ",
                "variant is the separate method `mixis_bal` (est_mixis_bal), ",
                "because it needs its own mixture fit."))
  core <- .lb_mixis_core(ad, spec, full, cfg, rep_id, sampling, memo,
                         "est_mixis")
  .lb_mixis_columns(core, spec, fold, "mixis", "est_mixis")
}

## Balanced-alpha mixture IS. Same closed form, a different mixture fit:
## `alpha = exp(e_psis - max e_psis)` enters the Stan target, so this
## method costs one more MCMC run per rep.
#' @noRd
est_mixis_bal <- function(ad, spec, full, fold, config, rep_id, sampling,
                          memo) {
  if (!is.null(config$balanced) && !isTRUE(config$balanced))
    stop(paste0("est_mixis_bal(): config$balanced is FALSE. `balanced` is this ",
                "method's identity, not a switch; the alpha = 1 method is ",
                "`mixis`."))
  cfg <- .lb_mixis_config(utils::modifyList(config %||% list(),
                                            list(balanced = TRUE)))
  core <- .lb_mixis_core(ad, spec, full, cfg, rep_id, sampling, memo,
                         "est_mixis_bal")
  .lb_mixis_columns(core, spec, fold, "mixis_bal", "est_mixis_bal")
}
