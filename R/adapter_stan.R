## adapter_stan.R --- cells whose model is a Stan file.
##
## Seven cells: the five posteriordb-origin ones (`Mh`, `Mtbh`, `Mth`,
## `lsat`, `mcycle_gp`) and the two cells from the Paananen experiments
## (`phase2a`, `phase3`). The shipped `.rds` is the Stan data list, so
## `standata()` only applies the subset rule.
##
## One subset rule for all seven cells: set a weight to zero. Every
## program declares `vector<lower=0>[N] weights` and uses
## `target += dot_product(weights, log_lik_vec)`, so a held-out
## observation has weight 0. `N` does not change, and `log_lik` in
## generated quantities keeps all `N` columns. Thus a fold refit can be
## compared column by column with the full fit, and `brute` can read the
## held-out score from the fold refit. The full fit has all weights 1.
##
## `standata()` refuses a data list without `weights`. The other rule,
## to drop the held-out rows, puts the fold `log_lik` columns in
## training order. No estimator that reads a held-out score (e.g.
## `est_brute()`) can work with that order. No code subsets a Stan data
## list: a fold is a zeroed weight.

## ── Log-likelihood at unconstrained draws (moment matching) ───────────

## Names of the `parameters` block, without indices. `generate_quantities()`
## wants only the sampled parameters. `constrain_variables()` also
## returns the transformed parameters, which Stan computes again itself.
#' @noRd
.lb_stan_par_names <- function(model) {
  v <- tryCatch(model$variables(), error = function(e) NULL)
  if (is.null(v) || is.null(v$parameters)) return(character(0))
  names(v$parameters)
}

#' Fold log-likelihood at unconstrained parameter rows, for a stan cell
#'
#' The `log_lik_upars()` member of [adapter_stan()]. Same contract as
#' [brms_log_lik_upars()] and a different method, because a family table
#' cannot reconstruct the log-likelihood of a `stan` cell: the program is
#' the model.
#'
#' The function uses no hand-written R copy of the likelihood. An adapter
#' must not branch on `spec$id` (`R/adapter.R` header), and a per-cell
#' copy of a likelihood can become different from the Stan code.
#'
#' The method: constrain the rows
#' (`fit$constrain_variables()`, `.lb_constrain_draws()`), then run the
#' program's own `generated quantities` block on them with
#' `model$generate_quantities()`. All seven `stan` cells declare
#' `log_lik` there (`adapter_stan()`'s `extract_log_lik()` relies on the
#' same fact), so the value comes from the Stan code of the cell.
#'
#' Cost: one CmdStan `generate_quantities` run per call, against `S'`
#' rows. Moment matching calls it a few times per fold, and only on the
#' folds where it fires.
#'
#' @param bundle A fit bundle with a non-NULL `$fit` and `$model`: the fit
#'   constrains the rows, the model runs the generated quantities.
#' @param obs_idx Observation indices of one fold, from [fold_obs()].
#'   They index the columns of the bundle's `log_lik`, i.e. the
#'   observations of the standata the bundle was fitted on.
#' @param sig_figs significant digits of the generated-quantities
#'   output; `NULL` is the CmdStan default (8). The adapter passes the
#'   precision of the cell (18 for a cell with a `cholesky_factor_corr`
#'   parameter, [sampling_for()]), and the brms
#'   generated-quantities path passes 18.
#' @return A function `(upars, sum_obs = TRUE)`; see
#'   [brms_log_lik_upars()] for the two return shapes.
#' @export
stan_log_lik_upars <- function(bundle, obs_idx, sig_figs = NULL) {
  if (is.null(bundle$fit))
    stop(paste0("log_lik_upars: the bundle has no fit object, so ",
                "constrain_variables() cannot map the unconstrained rows ",
                "back. A draws-only bundle can run psis, not psis_mm."))
  if (is.null(bundle$model))
    stop(paste0("log_lik_upars: the bundle has no CmdStanModel, so the ",
                "generated-quantities block cannot be re-run at the ",
                "perturbed draws. Keep the model in the bundle (a stripped ",
                "fixture drops it; see R/fixtures.R)."))
  sd <- bundle$standata
  if (is.null(sd))
    stop("log_lik_upars: the bundle has no standata")
  model <- bundle$model
  fit <- bundle$fit
  pars <- .lb_stan_par_names(model)
  if (!length(pars))
    stop("log_lik_upars: cannot read the model's `parameters` block names")
  obs <- as.integer(obs_idx)
  ## `max(integer(0))` is -Inf, so the column check of the closure below
  ## passes and `rowSums()` of no column gives a fold log-likelihood of 0.
  if (length(obs) == 0L)
    stop("log_lik_upars: obs_idx is empty")
  seed <- as.integer((bundle$meta %||% list())$seed %||% 1L)
  function(upars, sum_obs = TRUE) {
    con <- .lb_constrain_draws(fit, upars)
    gq <- model$generate_quantities(
      fitted_params = .lb_gq_fitted_params(fit, con, pars),
      data = sd, seed = seed, parallel_chains = 1L, sig_figs = sig_figs)
    ll <- .lb_gq_log_lik(gq$draws())
    if (is.null(ll))
      stop("log_lik_upars: the generated quantities carry no log_lik")
    if (max(obs) > ncol(ll))
      stop(sprintf("log_lik_upars: obs_idx outside 1:%d", ncol(ll)))
    ll <- ll[, obs, drop = FALSE]
    if (isTRUE(sum_obs)) rowSums(ll) else ll
  }
}

## ── The adapter ───────────────────────────────────────────────────────

#' Adapter for `stan`-class cells
#'
#' [adapter_base()] with `standata()`, `n_obs()`, `extract_log_lik()`
#' and `log_lik_upars()` ([stan_log_lik_upars()]) replaced. Everything
#' else (the fit sites, including `fit_mixture()`, and the
#' unconstrained-space helpers) is the shared implementation.
#'
#' # `standata()`
#'
#' The shipped data list is the Stan data. `standata()` copies it and
#' applies:
#'
#' * `mixis <- 0L`, the standard (non-mixture) posterior, when the list
#'   has a `mixis` element or the cell declares
#'   `adapter_opts$mixis_mode = "data_flag"`. All seven base programs
#'   declare the flag, but only five data files carry it; this function
#'   adds it for `phase2a` and `phase3`. The mixture fit sets `1L`.
#' * for a training subset, the one rule of the file header: zero the
#'   weights of the held-out observations. `N` does not change, so
#'   column `i` of the `log_lik` of a fold bundle is observation `i`.
#'   The function refuses a data list without `weights`; the file header
#'   gives the reason.
#'
#' `attr(standata, "lb_train_idx")` records the training rows, so a
#' caller can find the zero weights without a comparison of vectors.
#'
#' # `n_obs()`
#'
#' `length(data$weights)`, else the `N` scalar. [n_folds()] uses the
#' same definition for `stan` cells, so the two always agree.
#'
#' @return The adapter list, see [adapter_base()].
#' @export
#' @examples
#' ad <- adapter_stan()
#' ad$n_obs(resolve_model("phase3"), list(N = 60L, y = rnorm(60)))
adapter_stan <- function() {

  n_obs <- function(spec, data) {
    spec <- resolve_model(spec)
    if (!is.list(data) || is.data.frame(data))
      stop(sprintf("n_obs(%s): stan cells need a Stan data list, got %s",
                   spec$id, paste(class(data), collapse = "/")))
    if (!is.null(data$weights)) return(length(data$weights))
    if (!is.null(data$N)) return(as.integer(data$N))
    stop(sprintf("n_obs(%s): Stan data has neither $weights nor $N (elements: %s)",
                 spec$id, paste(names(data), collapse = ", ")))
  }

  standata <- function(spec, data, train_idx = NULL) {
    spec <- resolve_model(spec)
    if (!is.list(data) || is.data.frame(data))
      stop(sprintf("standata(%s): stan cells need a Stan data list, got %s",
                   spec$id, paste(class(data), collapse = "/")))
    out <- data
    n <- n_obs(spec, data)
    ## The mixture flag. Declared in every base program of the seven
    ## stan cells; absent from two of the seven data files.
    if (!is.null(out$mixis) ||
        identical(spec$adapter_opts$mixis_mode, "data_flag"))
      out$mixis <- 0L
    if (is.null(train_idx)) {
      attr(out, "lb_train_idx") <- seq_len(n)
      return(out)
    }
    ## The NA check runs before `sort()`, which drops NA: `c(1, NA)` would
    ## otherwise become the training set `1` and hold out every other row.
    train_idx <- suppressWarnings(as.integer(train_idx))
    if (anyNA(train_idx))
      stop(sprintf("standata(%s): train_idx has NA; it must be indices in 1:%d",
                   spec$id, n))
    train_idx <- sort(unique(train_idx))
    if (length(train_idx) == 0L)
      stop(sprintf("standata(%s): train_idx is empty", spec$id))
    if (min(train_idx) < 1L || max(train_idx) > n)
      stop(sprintf("standata(%s): train_idx outside 1:%d", spec$id, n))
    ## One rule for every stan cell: keep `N` and zero the held-out
    ## weights. A data list without `weights` is a defect (see the file
    ## header).
    if (is.null(out$weights))
      stop(sprintf(paste0("standata(%s): the Stan data list has no `weights`. ",
                          "Every stan cell holds a fold out by zeroing its ",
                          "weight, so the program must declare ",
                          "`vector<lower=0>[N] weights` and the data list must ",
                          "carry it (add it to the cell data file). ",
                          "Elements: %s"),
                   spec$id, paste(names(out), collapse = ", ")))
    out$weights <- as.numeric(seq_len(n) %in% train_idx)
    attr(out, "lb_train_idx") <- train_idx
    out
  }

  ## All seven base programs emit `log_lik` in generated quantities
  ## (verified against `inst/stan/*.stan`). A NULL here therefore means
  ## the wrong Stan file was compiled, or the fit lost its generated
  ## quantities. In both cases the function fails, so that no PSIS
  ## column downstream is padded with NA.
  base_extract_log_lik <- adapter_base()$extract_log_lik
  extract_log_lik <- function(bundle) {
    ll <- base_extract_log_lik(bundle)
    if (is.null(ll))
      stop(sprintf("extract_log_lik(%s): the fit has no log_lik variable; every stan cell's program declares one",
                   bundle$meta$cell %||% "?"))
    ll
  }

  ## The physical bound of the held-out likelihood, per cell:
  ##   Mh, Mtbh, Mth, lsat (binomial, bernoulli)  1
  ##   phase2a (poisson)   dpois(y_i, y_i)
  ##   phase3 (gaussian)   soft bound from the fold refit's `sigma` draws
  ##   mcycle_gp (gaussian) `Inf`: its program has no `sigma` variable
  ##                       (the scale is a GP).
  ## The family is the registry's `spec$family`. Only the count families
  ## read the response; the bound of the other families does not depend
  ## on it, so `y_i = 0` is a finite placeholder there. Any error gives
  ## `Inf`.
  y_bound <- function(bundle, obs_idx) {
    tryCatch({
      spec <- resolve_model(bundle$meta$cell)
      fam <- spec$family
      obs <- as.integer(obs_idx)
      y <- as.numeric(bundle$standata$y)
      ## The cell's own bound replaces the family table.
      own <- .lb_cell_p_max(spec, y, obs)
      if (!is.null(own)) return(own)
      sigma_min <- if (fam %in% c("gaussian", "student")) tryCatch({
        d <- .lb_plain_draws(bundle$draws)
        s <- if ("sigma" %in% colnames(d)) as.numeric(d[, "sigma"]) else NULL
        if (length(s) && all(is.finite(s)))
          unname(stats::quantile(s, probs = 0.05)) else NULL
      }, error = function(e) NULL) else NULL
      ## One `sigma` for every observation of the fold, and the response
      ## only for the count families; the bound of the other families
      ## does not read it, so `0` is a finite placeholder there.
      .lb_dup_fold_y_bound(
        fam, obs,
        y_at = function(i)
          if (fam %in% c("poisson", "negbinomial")) y[i] else 0,
        sigma_min_at = function(i) sigma_min)
    }, error = function(e) Inf)
  }

  adapter_base(list(standata = standata, n_obs = n_obs,
                    extract_log_lik = extract_log_lik,
                    ## The precision of the cell reaches the
                    ## generated-quantities output of the fold
                    ## log-likelihood; the bundle names its cell.
                    log_lik_upars = function(bundle, obs_idx)
                      stan_log_lik_upars(
                        bundle, obs_idx,
                        sig_figs = .lb_gq_sig_figs((bundle$meta %||% list())$cell)),
                    y_bound = y_bound))
}
