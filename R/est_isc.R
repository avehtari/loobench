## est_isc.R --- `psis_int_la_isc`: the split-RQMC importance-sampling
## correction of the embedded-Laplace group marginal (METHODS.md §8.6).
##
## WHAT IT IS. Integration mode `la` replaces the inner integral
## `I_g(phi) = int p(y_g | b, phi) N(b | 0, K(phi)) db` by its Laplace
## approximation `log_lik_g_la`. That approximation has a bias, and this
## method removes the bias instead of only flagging it. For every
## (posterior draw `phi`, held-out group `g`) it estimates `I_g(phi)` by
## importance sampling against the Laplace normal. The outer PSIS-LOGO
## step then runs on the corrected per-draw matrix.
##
## PER-DRAW CORRECTION. The method corrects every posterior draw. A
## constant per-fold shift (one `delta_g` estimated on a draw subsample)
## is PSIS-invariant, so it cannot move the outer diagnostic. On verbagg
## the outer `k_max` stays at 1.14 under a shift and drops to 0.79 under
## the per-draw correction, at the same elpd. The method runs only in
## Stan. An unavailable Stan engine is an error and has no fallback: a
## fallback would let a sweep finish without the correction.
##
## ── THE COMPUTATION ──────────────────────────────────────────────────
##
##   1. Build the standata: the cell's full-data Stan data plus the
##      solver and split-RQMC controls ([isc_standata()]).
##   2. Build the fitted params: the shell's `parameters` block, by
##      name, from the full-fit draws, in (iter, chain, par) shape
##      ([isc_parameters()]).
##   3. Run the cell's shell (`spec$programs$isc`) as standalone
##      generated quantities.
##   4. Read back `log_lik_g_la`, `k_isc`, `ess_isc` and `isc_rep`
##      (column-major `g + N_1 * (r - 1)`).
##   5. Combine the replicates with the Jensen debias
##      ([isc_combine_replicates()]).
##   6. Run the outer PSIS-LOGO on the corrected matrix.
##
## ── FOUR DESIGN CHOICES ──────────────────────────────────────────────
##
## 1. OUTER PSIS CONVENTION. The outer step uses [psis_elpd_fold()]:
##    `r_eff = 1` for the tail, and the delta-form MCSE with the `r_eff`
##    of the influence series. That is the package convention for every
##    PSIS call, and `R/est_integrated.R` uses it too.
##    `mcse_psis_int_la_isc_loopkg` is the loo variant. No column-max shift
##    before `exp()` is necessary: both MCSEs shift per column.
## 2. ONE PSIS MCSE. `mcse_psis_int_la_isc` is the PSIS MCSE. Under
##    the per-draw correction there is no delta subsample and therefore
##    no "MC error of delta_g" term to propagate. The cell-total IJ is a
##    column: `mcse_psis_int_la_isc_ij`, the covariance-aware per-rep
##    scalar of the PSIS family (`R/est_psis.R`), computed on the
##    corrected matrix. It needs only the full fit, so it does not
##    need `needs = "all_folds"`.
## 3. ONE PROVENANCE COLUMN. The configuration is registry data
##    (`METHOD_REGISTRY$psis_int_la_isc$config`) and belongs in the
##    manifest, not in every fold row. Only `la_isc_engine_used` is a
##    column, because it is the artifact check: the audit checks the
##    engine, not `EXIT = 0`.
## 4. PARSED PARAMETER LIST. The per-cell parameter list comes from the
##    source and is not hardcoded. An out-of-date parameter list is a
##    hard cmdstanr rejection ("Mismatch between model and
##    fitted_parameters"). Here the shell is `spec$programs$isc` and
##    `pars` is the shell's own `parameters` block, read from the source
##    by [isc_parameters()].
##
## ── THIS METHOD NEEDS A CmdStan THAT HAS `laplace_latent_solve_tol` ──
##
## The GQ shells call `laplace_latent_solve_tol`. CmdStan 2.40.0 and later
## have it; 2.39.0 and older do not. With an older build the model does
## not compile. A directory name does not give the version: check
## `stanc --version`.
## `.lb_isc_compile()` re-raises the compile error with the build
## requirement and has no fallback. A silent fallback would let a sweep
## exit 0 without the correction.

# ── Configuration ──────────────────────────────────────────────────────

#' Non-tunable controls of the ISC generated-quantities shell
#'
#' The fields of the GQ standata that are not method configuration.
#' Each value comes from a measurement; do not re-derive them.
#'
#' * `psis_smooth = 0`: smoothing the inner weights gives the best
#'   variance and the worst RMSE.
#' * the `nu_*` block: tuning is off. Tail matching selects the wrong
#'   `nu` (measured: right on gcse_bb, wrong on verbagg); the split
#'   proposal supplies the coverage instead. The
#'   probe radius, grid and lambda bounds keep fixed values so that
#'   `nu_mode = 1` remains reproducible.
#' * `preint_G` / `gh_x` / `gh_w`: pre-integration is declared
#'   only by the verbagg shell and is not viable. `0` is its
#'   off-value, so the capability check of [isc_standata()] never refuses
#'   it.
#'
#' `tolerance` and `solver` are not in this list: they are the
#' embedded-Laplace solver controls that every integrated program
#' shares, and they come from [LB_INTEGRATE_CONTROLS] (`1e-6` / `1`).
#' `tolerance` is not tunable: `1e-2` moves the verbagg cell total from
#' 22 to 66. `solver = 2` returns NaN without an error, and `solver = 3`
#' crashes the chain.
#'
#' @format A named list.
#' @export
LB_ISC_FIXED <- list(
  psis_smooth   = 0L,
  nu_mode       = 0L,
  nu_probe_r    = 3.0,
  nu_grid       = 161L,
  nu_lam_max    = 0.4,
  nu_lam_normal = 0.01,
  preint_G      = 0L,
  gh_x          = numeric(0),
  gh_w          = numeric(0))

## Method config name -> Stan data name. The left side is
## `METHOD_REGISTRY$psis_int_la_isc$config`; the right side is what the
## `data` block of a `*_la_isc_gq_ext.stan` shell declares.
##
## `mode`, `engine`, `chains` and `draws` are absent on purpose:
## `mode` is the integration mode the shell implements by construction,
## `engine` selects this module, `chains` shapes the fitted-params array
## and `draws` is an R-engine field with no effect here (see
## [isc_standata()]).
##
## `isc_group` is the group selector of the shell: `0` corrects every
## group, `g > 0` corrects only group `g`. A fold refit needs one group,
## so `brute_int_la_isc` sets it and pays one group instead of `N_1`.
## Three shells declare it; the others take `0` only.
#' @noRd
.LB_ISC_CONFIG_TO_STANDATA <- c(mis       = "M_IS",
                                qmc       = "qmc_mode",
                                r         = "R_med",
                                nu        = "nu_prop",
                                split     = "split_mode",
                                splitvar  = "split_variant",
                                split_r   = "split_probe_r",
                                isc_group = "isc_group")

## The registry defaults with the caller's overrides applied. The registry
## is the only source of the defaults, so a configuration change is a
## one-line registry edit and needs no second table here.
#' @noRd
.lb_isc_config <- function(config = list()) {
  cfg <- utils::modifyList(METHOD_REGISTRY[["psis_int_la_isc"]]$config,
                           config %||% list())
  int1 <- function(nm) {
    v <- suppressWarnings(as.integer(cfg[[nm]]))
    if (length(v) != 1L || is.na(v))
      stop(sprintf("psis_int_la_isc: config$%s must be a single integer, got %s",
                   nm, paste(format(cfg[[nm]]), collapse = " ")))
    v
  }
  num1 <- function(nm) {
    v <- suppressWarnings(as.numeric(cfg[[nm]]))
    if (length(v) != 1L || is.na(v))
      stop(sprintf("psis_int_la_isc: config$%s must be a single number, got %s",
                   nm, paste(format(cfg[[nm]]), collapse = " ")))
    v
  }
  cfg$mis <- int1("mis")
  cfg$qmc <- int1("qmc")
  cfg$r <- int1("r")
  cfg$split <- int1("split")
  cfg$splitvar <- int1("splitvar")
  cfg$chains <- int1("chains")
  ## The group selector is not registry data: an estimator sets it per
  ## fold. `0` is its off-value and corrects every group. The upper bound
  ## is `N_1`, which the shell's own `int<lower=0, upper=N_1>` checks.
  if (is.null(cfg$isc_group)) cfg$isc_group <- 0L
  cfg$isc_group <- int1("isc_group")
  cfg$nu <- num1("nu")
  cfg$split_r <- num1("split_r")
  if (cfg$mis < 1L)
    stop(sprintf("psis_int_la_isc: config$mis must be >= 1, got %d", cfg$mis))
  if (cfg$r < 1L)
    stop(sprintf("psis_int_la_isc: config$r must be >= 1, got %d", cfg$r))
  if (cfg$isc_group < 0L)
    stop(sprintf("psis_int_la_isc: config$isc_group must be >= 0, got %d",
                 cfg$isc_group))
  ## `qmc_mode = 3` (Sobol') is rejected inside every shell, so refuse it
  ## here where the message can say which values exist.
  if (!cfg$qmc %in% c(0L, 1L, 2L, 4L))
    stop(sprintf(paste0("psis_int_la_isc: config$qmc must be 0 (plain MC), 1 ",
                        "(shifted lattice), 2 (lattice + tent, the default) or 4 ",
                        "(random generating vector + tent); 3 (Sobol') is not ",
                        "implemented in the Stan shells. Got %d"), cfg$qmc))
  if (!cfg$split %in% c(0L, 1L))
    stop(sprintf("psis_int_la_isc: config$split must be 0 or 1, got %d",
                 cfg$split))
  if (!cfg$splitvar %in% c(1L, 2L))
    stop(sprintf(paste0("psis_int_la_isc: config$splitvar must be 1 ",
                        "(half-mass) or 2 (two-piece, the default), got %d"),
                 cfg$splitvar))
  if (cfg$nu < 0)
    stop(sprintf("psis_int_la_isc: config$nu must be >= 0, got %s",
                 format(cfg$nu)))
  if (cfg$split_r <= 0)
    stop(sprintf("psis_int_la_isc: config$split_r must be > 0, got %s",
                 format(cfg$split_r)))
  cfg
}

## The engine check: Stan only, an unavailable engine is an error. The R
## engine is not in this package, so a request for it gets an error here
## that says so, not a later failure inside the GQ.
#' @noRd
.lb_isc_require_engine <- function(cfg, spec, who = "est_psis_int_la_isc") {
  eng <- as.character(cfg$engine %||% "")
  if (identical(eng, "stan")) return(invisible(TRUE))
  stop(sprintf(paste0("%s(%s): config$engine is \"%s\"; the ",
                      "only engine is \"stan\". The R engine ",
                      "(a constant per-fold shift on an ",
                      "isc_draws subsample) is NOT implemented: it cannot move the ",
                      "outer PSIS diagnostic, and a silent fallback to it ",
                      "would waste a full sweep."),
               who, resolve_model(spec)$id, eng))
}

## Every control the shells can declare, at the configured values.
#' @noRd
.lb_isc_controls <- function(cfg) {
  out <- list(tolerance = as.numeric(LB_INTEGRATE_CONTROLS$tolerance),
              solver    = as.integer(LB_INTEGRATE_CONTROLS$solver))
  for (nm in names(.LB_ISC_CONFIG_TO_STANDATA)) {
    v <- cfg[[nm]]
    out[[.LB_ISC_CONFIG_TO_STANDATA[[nm]]]] <-
      if (nm %in% c("nu", "split_r")) as.numeric(v) else as.integer(v)
  }
  utils::modifyList(out, LB_ISC_FIXED)
}

# ── The per-cell GQ shell ──────────────────────────────────────────────

## The cells whose registry entry declares an ISC shell. Derived, so the
## error message below stays correct when a cell is added.
#' @noRd
.lb_isc_cells <- function() {
  Filter(function(id) {
    rel <- (MODEL_REGISTRY[[id]]$programs %||% list())$isc
    !is.null(rel) && nzchar(rel)
  }, names(MODEL_REGISTRY))
}

#' Path of a cell's ISC generated-quantities shell
#'
#' `spec$programs$isc`, the `*_la_isc_gq_ext.stan` program that
#' implements the split-RQMC correction for that cell. The method exists
#' only where this file exists: the shell carries the cell's own group
#' log-likelihood, its prior covariance and its parameter block, so it
#' cannot be shared between cells.
#'
#' Per-cell availability is a registry rule.
#' `METHOD_REGISTRY$psis_int_la_isc$requires_program` is `"isc"`, so
#' [resolve_methods()] refuses the id on a cell without the shell and
#' excludes it from the `"headline"` keyword. The `classes` and
#' `fold_kinds` checks are not sufficient: `psis_int_la_isc` is
#' `classes = c("brms", "stan")`, `fold_kinds = "logo"`, so every LOGO
#' cell passes them. Without the rule, `--methods headline` on
#' `sleep_group` resolves the method, and the task fails here after the
#' full fit has run.
#'
#' This refusal is a second check. It covers a direct call to
#' the estimator, a cell that declares the role with a path that does not
#' exist, and any caller that bypasses [resolve_methods()]. It also names
#' the cells that do have a shell, which the registry check cannot.
#'
#' @param spec Cell id or registry entry.
#' @return Absolute path of the `.stan` shell.
#' @export
#' @examples
#' basename(isc_stan_file("gcse_bb_group"))
isc_stan_file <- function(spec) {
  spec <- resolve_model(spec)
  rel <- (spec$programs %||% list())$isc
  if (is.null(rel) || !nzchar(rel))
    stop(sprintf(paste0("psis_int_la_isc is not available on cell %s: it ",
                        "declares no programs$isc (it declares %s). The ",
                        "split-RQMC correction needs that cell's own ",
                        "*_la_isc_gq_ext.stan shell, which carries its group ",
                        "log-likelihood and its parameter block. The cells ",
                        "that have one are: %s."),
                 spec$id,
                 if (length(spec$programs))
                   paste(names(spec$programs), collapse = ", ") else "none",
                 paste(.lb_isc_cells(), collapse = ", ")))
  path <- .lb_cell_path(spec, rel)
  if (!file.exists(path))
    stop(sprintf("cell %s: %s not found at %s", spec$id, rel, path))
  path
}

#' Parameters the ISC shell expects as fitted parameters
#'
#' The names of the shell's `parameters` block, in declaration order.
#' CmdStan matches a standalone generated-quantities run against that
#' block exactly, so the fitted-params draws must carry these variables,
#' in this order, and nothing else. A hand-written list per cell can
#' become out of date: an omitted `phi` on `gcse_bb_group`, or an `L_1`
#' that the uncorrelated `verbagg_m*` cells do not have, is a hard
#' cmdstanr rejection. A list read from the source is always current.
#'
#' The shells declare the brms transformed parameters `r_1_*` (the
#' per-group latents) as parameters, because they are the warm start of
#' the Laplace solve. The full fit carries them as draws, so the
#' fitted-params array is assembled from the fit's draws by name and not
#' from its CSV.
#'
#' @param spec Cell id or registry entry.
#' @return Character vector of parameter names.
#' @export
#' @examples
#' isc_parameters("gcse_bb_group")
isc_parameters <- function(spec) {
  path <- isc_stan_file(spec)
  v <- .lb_stan_decls(.lb_stan_block(.lb_stan_lines(path), "parameters"))
  v <- v[!is.na(v)]
  if (!length(v))
    stop(sprintf("isc_parameters(%s): %s declares no parameters",
                 resolve_model(spec)$id, basename(path)))
  unname(v)
}

# ── The GQ standata ────────────────────────────────────────────────────

#' Stan data for the ISC generated-quantities shell
#'
#' The cell's own Stan data, plus the solver and split-RQMC controls the
#' shell declares.
#'
#' `base_standata` must be the cell's full-data Stan data
#' (`ad$standata(spec, data, train_idx = NULL)`, the same object the
#' integrate-loo GQ receives). The shell declares the whole brms data
#' block (`N`, `Y`, `K`, `X`, `Kc`, `N_1`, `M_1`, `J_1`, `Z_1_*`, …), and
#' CmdStan rejects a custom preparation object with a generic message.
#' Without this rule, a rep can end with zero ISC columns and exit
#' code 0.
#'
#' Four rules:
#'
#' 1. The mixture flags are stripped. A mixture-tilted data set would
#'    silently change the integrand.
#' 2. A control that the shell does not declare is never set, and an
#'    active request that the shell does not declare is a hard error.
#'    cmdstanr silently ignores data a model does not declare. Without
#'    this check, a shell that does not declare `split_mode` runs without
#'    the split proposal while the provenance records `split_mode = 1`.
#'    "Active" means different from the option's off-value, so the check
#'    never refuses the defensive `preint_G = 0`.
#' 3. A declared variable that is not supplied is a hard error here.
#'    CmdStan errors on it too, but only after a compile, and inside a
#'    daemon its message is easy to lose.
#' 4. `config$isc_group` selects one group. `0` corrects every group;
#'    `g > 0` corrects only group `g` and leaves the other entries of
#'    every per-group output NaN. A value above `0` on a shell that does
#'    not declare `isc_group` is a hard error: cmdstanr would drop it and
#'    the shell would correct all `N_1` groups.
#'
#' `config$draws` has no effect. It is the posterior subsample size of
#' the per-fold-shift variant, which this package does not implement;
#' the Stan engine corrects every draw. It stays in the registry config
#' for provenance only. `est_psis_int_la_isc()` reports it on each GQ
#' pass and never applies it.
#'
#' @param spec Cell id or registry entry.
#' @param config Method configuration; the missing fields are taken from
#'   `METHOD_REGISTRY$psis_int_la_isc$config` (the default ISC
#'   configuration, METHODS.md §8.6).
#' @param base_standata The cell's full-data Stan data list.
#' @return A Stan data list for `spec$programs$isc`.
#' @export
#' @examples
#' f <- isc_stan_file("gcse_bb_group")
#' base <- setNames(vector("list", length(stan_data_vars(f))), stan_data_vars(f))
#' isc_standata("gcse_bb_group", list(), base)$M_IS
isc_standata <- function(spec, config, base_standata) {
  spec <- resolve_model(spec)
  path <- isc_stan_file(spec)
  declared <- stan_data_vars(path)
  cfg <- .lb_isc_config(config)
  ctl <- .lb_isc_controls(cfg)

  ## (4) The group selector, before the generic check: the consequence of
  ## a dropped `isc_group` is a cost of `N_1` groups instead of one, not
  ## a mislabeled configuration, so the message says that.
  if (!identical(cfg$isc_group, 0L) && !("isc_group" %in% declared))
    stop(sprintf(paste0("isc_standata(%s): isc_group = %d, but %s does NOT ",
                        "declare isc_group. cmdstanr would drop the request ",
                        "silently and the shell would correct every one of ",
                        "the N_1 groups. Port the selector into the shell, ",
                        "or set isc_group = 0."),
                 spec$id, cfg$isc_group, basename(path)))
  ## The shell's own `int<lower=0, upper=N_1>` rejects a group above the
  ## count, but only after a compile and inside a daemon. The cell's
  ## standata carries `N_1`, so the refusal belongs here. A value below 1
  ## is not a group count (the shells declare `int<lower=1> N_1`), so the
  ## check skips it and the completeness check below reports it.
  n1 <- suppressWarnings(as.integer((base_standata %||% list())$N_1))
  if (!identical(cfg$isc_group, 0L) && length(n1) == 1L && !is.na(n1) &&
        n1 >= 1L && cfg$isc_group > n1)
    stop(sprintf(paste0("isc_standata(%s): isc_group = %d, but the cell has ",
                        "N_1 = %d group(s). The selector is a group index, ",
                        "not a fold count."),
                 spec$id, cfg$isc_group, n1))

  ## (2) The capability check, in the direction cmdstanr cannot check.
  active <- c(split_mode = !identical(cfg$split, 0L),
              qmc_mode   = !identical(cfg$qmc,   0L),
              R_med      = !identical(cfg$r,     1L))
  unsupported <- setdiff(names(active)[active], declared)
  if (length(unsupported))
    stop(sprintf(paste0("isc_standata(%s): %s does NOT declare {%s}. cmdstanr ",
                        "would drop the request silently and the arm would be ",
                        "MISLABELLED as the requested configuration while running without it. Port the ",
                        "feature into ",
                        "the shell, or set the option to its off-value ",
                        "explicitly."),
                 spec$id, basename(path),
                 paste(unsupported, collapse = ", ")))

  sd <- as.list(base_standata %||% list())
  ## (1) No mixture tilt in an integrated GQ.
  sd$mixis <- NULL
  sd$mixis_alpha <- NULL
  ## The controls replace anything of the same name in `base_standata`:
  ## `tolerance` and `solver` are also integrate-loo controls, and the
  ## ISC values are the non-tunable ones.
  for (nm in intersect(names(ctl), declared)) sd[[nm]] <- ctl[[nm]]
  ## Nothing the shell does not declare, so the object is checkable
  ## against the source without a compiler.
  sd <- sd[intersect(names(sd), declared)]

  ## (3) Completeness.
  missing <- setdiff(declared, names(sd))
  if (length(missing))
    stop(sprintf(paste0("isc_standata(%s): %s declares %s, which the cell's ",
                        "standata does not supply. Pass the cell's full-data ",
                        "Stan data (ad$standata(spec, data, train_idx = ",
                        "NULL)), not a bespoke preparation object."),
                 spec$id, basename(path),
                 paste(missing, collapse = ", ")))
  sd[declared]
}

# ── The generated-quantities pass ──────────────────────────────────────

## `log(mean(exp(.)))` over the replicate dimension of an
## `S x N_1 x R` array.
#' @noRd
.lb_isc_logmeanexp <- function(a) {
  mx <- apply(a, c(1L, 2L), max)
  ## The shift protects against overflow and needs a finite value. A
  ## cell whose maximum is `-Inf` has `-Inf` in every replicate: its
  ## mean on the natural scale is 0 and its log is `-Inf`, but the shift
  ## would compute `-Inf - (-Inf) = NaN`. A cell with a NaN has NaN as
  ## its maximum. Both take the shift 0, which keeps the arithmetic
  ## exact: `exp(-Inf) = 0` gives `-Inf` back, and NaN stays NaN.
  sh <- mx
  sh[!is.finite(sh)] <- 0
  sh + log(apply(exp(sweep(a, c(1L, 2L), sh, "-")), c(1L, 2L), mean))
}

#' Combine the ISC replicates into the corrected log-marginal
#'
#' The debias of the RQMC replicates. With `R >= 2` independent
#' Cranley-Patterson randomizations (Cranley and Patterson 1976) the replicates
#' are iid whatever point set is inside them. So the function averages
#' the estimate on the natural scale first and adds `s^2 / (2R)` on the
#' log scale (at `R = 2` this is the `(a - b)^2 / 8` form). An average of
#' the logs would keep the full per-replicate Jensen bias.
#'
#' The closed form `1 / (2 ess) - 1 / (2 M_IS)` is an IID result. It is
#' valid for plain MC with one shot and invalid under RQMC, where it
#' overcorrects by the lattice's variance-reduction factor (+0.19 nat at
#' `M_IS = 128`). Single-shot RQMC therefore has no valid debias and gets
#' none; the `kind` field records this.
#'
#' `debias = "none"` returns the plain replicate mean, `log mean_r
#' exp(log I_hat_r)`, with no term on the log scale. It is the form for
#' an estimator that averages `exp()` of the column afterwards:
#' `brute_int_la_isc` reports `log mean_s I_g(theta_s)`, so the quantity
#' that must be unbiased is `I_g(theta_s)` on the natural scale, and the
#' replicate mean is already unbiased for it. The log-scale term would
#' then be an overcorrection. The two MixIS methods and
#' `psis_int_la_isc` read `log I_g` itself and keep `debias = "log"`.
#'
#' A `(draw, group)` cell that the pass did not compute is NaN in every
#' replicate, and stays NaN here: the combination runs per cell, so one
#' group's columns do not change another group's.
#'
#' @param rep_arr `S x N_1 x R` array of per-replicate `log I_g`
#'   (`isc_rep`).
#' @param ess_isc `S x N_1` matrix of inner ESS (`ess_isc`), used only by
#'   the closed form.
#' @param cfg Resolved method configuration.
#' @param debias `"log"` (the default) debiases on the log scale, as
#'   above. `"none"` returns the plain replicate mean.
#' @return List with `log_lik` (`S x N_1`, corrected), `raw` (replicate
#'   1, uncorrected), `s2` (`NULL` unless paired) and `kind`.
#' @export
#' @examples
#' a <- array(c(-1, -1.2, -0.9, -1.1), c(1, 2, 2))
#' isc_combine_replicates(a, NULL, METHOD_REGISTRY$psis_int_la_isc$config)$kind
#' isc_combine_replicates(a, NULL, list(), debias = "none")$kind
isc_combine_replicates <- function(rep_arr, ess_isc, cfg,
                                   debias = c("log", "none")) {
  debias <- match.arg(debias)
  cfg <- .lb_isc_config(cfg)
  d <- dim(rep_arr)
  if (length(d) != 3L)
    stop(sprintf("isc_combine_replicates(): expected an S x N_1 x R array, got %s",
                 paste(d, collapse = " x ")))
  s <- d[1L]
  n1 <- d[2L]
  r <- d[3L]
  raw <- matrix(rep_arr[, , 1L], s, n1)
  if (identical(debias, "none"))
    return(list(log_lik = .lb_isc_logmeanexp(rep_arr), raw = raw,
                s2 = if (r >= 2L) apply(rep_arr, c(1L, 2L), stats::var)
                     else NULL,
                kind = "natural_mean"))
  if (r >= 2L) {
    s2 <- apply(rep_arr, c(1L, 2L), stats::var)
    return(list(log_lik = .lb_isc_logmeanexp(rep_arr) + s2 / (2 * r),
                raw = raw, s2 = s2, kind = "paired_repvar"))
  }
  if (identical(cfg$qmc, 0L)) {
    if (is.null(ess_isc))
      stop("isc_combine_replicates(): the closed-form debias needs ess_isc")
    return(list(log_lik = raw + 1 / (2 * as.matrix(ess_isc)) -
                  1 / (2 * cfg$mis),
                raw = raw, s2 = NULL, kind = "ess_closed_form"))
  }
  list(log_lik = raw, raw = raw, s2 = NULL, kind = "none_invalid_under_qmc")
}

## The shell's `parameters` block, read from the full fit's draws and
## reshaped into the (iter, chain, parameter) array CmdStan expects.
##
## `chains > 1` is safe only on a CmdStan whose standalone GQ seeds the
## RNG of each chain with its chain id. A CmdStan without this fix seeds
## every chain identically and returns perfectly correlated inner
## weights. The default ISC configuration uses `chains = 1`.
#' @noRd
.lb_isc_fitted_params <- function(spec, bundle, cfg,
                                  who = "est_psis_int_la_isc",
                                  bundle_kind = "full fit") {
  pars <- isc_parameters(spec)
  cols <- lapply(pars, function(v)
    tryCatch(unclass(bundle$fit$draws(v, format = "matrix")),
             error = function(e)
               stop(sprintf(paste0("%s(%s, %s): the bundle has ",
                                   "no draws for \"%s\", which %s declares as ",
                                   "a parameter. CmdStan rejects a mismatched ",
                                   "fitted-params set outright. (%s)"),
                            who, resolve_model(spec)$id, bundle_kind, v,
                            basename(isc_stan_file(spec)),
                            conditionMessage(e)))))
  par_mat <- do.call(cbind, cols)
  s <- nrow(par_mat)
  nch <- if (cfg$chains > 1L && (s %% cfg$chains) == 0L) cfg$chains else 1L
  if (nch > 1L)
    lb_log(paste0("isc GQ %s: chains = %d. This needs a CmdStan with the ",
                  "standalone-GQ chain-id RNG fix; a CmdStan without it ",
                  "gives perfectly correlated inner weights."),
           resolve_model(spec)$id, nch)
  per <- s %/% nch
  arr <- array(NA_real_, dim = c(per, nch, ncol(par_mat)),
               dimnames = list(NULL, NULL, colnames(par_mat)))
  for (ch in seq_len(nch))
    arr[, ch, ] <- par_mat[((ch - 1L) * per + 1L):(ch * per), , drop = FALSE]
  list(draws = posterior::as_draws_array(arr), n_chains = nch, S = s)
}

## Compile the shell, naming the build requirement when it fails. With
## the wrong CmdStan the compile is where this method fails, and
## cmdstanr's own message ("An error occured during compilation!") does
## not name the cause.
#' @noRd
.lb_isc_compile <- function(path, spec, who = "est_psis_int_la_isc",
                            bundle_kind = "full fit") {
  tryCatch(compile_model(path), error = function(e)
    stop(sprintf(paste0("%s(%s, %s): %s did not compile. This ",
                        "shell calls laplace_latent_solve_tol, which needs ",
                        "CmdStan 2.40.0 or later (2.39.0 and older do NOT ",
                        "have it; a directory name does not give the ",
                        "version). Check `stanc --version` before you ",
                        "re-run; there is no R-engine fallback. (%s)"),
                 who, resolve_model(spec)$id, bundle_kind, basename(path),
                 conditionMessage(e))))
}

#' Corrected integrated log-likelihood of every group
#'
#' Runs the cell's ISC shell as standalone generated quantities on the
#' draws of `bundle` and returns the `S x N_1` matrix of split-RQMC
#' corrected group log-marginals. The shell reads the fitted parameters
#' by name, so every bundle that carries the shell's `parameters` block
#' as draws works. Which bundle, which memo key and which seed each
#' method passes:
#'
#' | method | bundle | memo key | seed |
#' |---|---|---|---|
#' | `psis_int_la_isc` | full fit | `isc_log_lik` | full fit |
#' | `mixis_int_la_isc` | mixture fit | `isc_log_lik_mix` | mixture fit |
#' | `mixis_bal_int_la_isc` | balanced mixture fit | `isc_log_lik_mix_bal` | balanced mixture fit |
#' | `brute_int_la_isc` | fold refit of fold `f` | `isc_log_lik_fold<f>` | fold refit |
#'
#' The seed of a pass is the seed of the fit whose draws it corrects, so
#' a re-run of the rep reproduces the Cranley-Patterson shifts. The
#' first three keys carry no fold id, so one pass serves every fold of
#' the rep; `brute_int_la_isc` has one pass per fold, because each fold
#' has its own refit.
#'
#' @param ad Adapter, see [adapter_for()].
#' @param spec Cell id or registry entry.
#' @param bundle The bundle to correct; `$fit` must still be available.
#' @param config Method configuration (defaults from the registry).
#' @param seed Optional GQ seed. It matters here, unlike in the
#'   integrate-loo GQ: the shell draws the Cranley-Patterson shifts and,
#'   under `qmc = 0`, the proposal points themselves.
#' @param group Optional group index. `NULL` (the default) corrects every
#'   group. A single integer `g >= 1` corrects only group `g`; the other
#'   columns of the result are NaN. A fold refit needs one group, so
#'   this keeps the cost of one refit pass at one group instead of
#'   `N_1`. The shell must declare `isc_group` ([isc_standata()]).
#' @param debias Replicate combination, see [isc_combine_replicates()].
#'   `"log"` (the default) debiases on the log scale, for a caller that
#'   reads `log I_g` itself. `"none"` returns the plain replicate mean,
#'   for a caller that averages `exp()` of the column afterwards
#'   (`brute_int_la_isc`).
#' @param who Name of the calling method, for the error messages of the
#'   fitted-params step and of the compile.
#' @param bundle_kind Kind of bundle (`"full fit"`, `"standard mixture
#'   fit"`, `"fold refit"`, ...). It follows the cell in those messages,
#'   so they read `est_brute_int_la_isc(gcse_bb_group, fold refit)`.
#' @return `S x N_1` numeric matrix, with `attr(., "isc")` carrying the
#'   uncorrected values, the replicate variance, the debias `kind` and the
#'   inner diagnostics.
#' @export
isc_log_lik <- function(ad, spec, bundle, config = list(), seed = NULL,
                        group = NULL, debias = c("log", "none"),
                        who = "isc_log_lik", bundle_kind = "fit") {
  debias <- match.arg(debias)
  spec <- resolve_model(spec)
  cfg <- .lb_isc_config(if (is.null(group)) config
                        else utils::modifyList(config %||% list(),
                                               list(isc_group = group)))
  path <- isc_stan_file(spec)
  if (is.null(bundle$fit))
    stop(sprintf(paste0("isc_log_lik(%s): the bundle has no ",
                        "CmdStanMCMC (fit = NULL). %s runs as standalone ",
                        "generated quantities on the fit's draws."),
                 spec$id, basename(path)))
  data <- ad$load_data(spec)
  sd <- isc_standata(spec, cfg, ad$standata(spec, data, train_idx = NULL))
  fp <- .lb_isc_fitted_params(spec, bundle, cfg, who, bundle_kind)
  model <- .lb_isc_compile(path, spec, who, bundle_kind)
  seed <- as.integer(seed %||% seed_for(spec, bundle$meta$rep_id %||% 1L,
                                        "full"))
  lb_log(paste0("isc GQ %s: %s, M_IS = %d, qmc = %d, R = %d, split = %d/%g, ",
                "nu = %g, %s, all %d draws corrected (config$draws = %s is an ",
                "R-engine field and is NOT applied)"),
         spec$id, basename(path), cfg$mis, cfg$qmc, cfg$r, cfg$splitvar,
         cfg$split_r, cfg$nu,
         if (identical(cfg$isc_group, 0L)) "every group"
         else sprintf("group %d only", cfg$isc_group),
         fp$S, format(cfg$draws))
  .lb_isc_run_gq(model, fp$draws, fp$n_chains, sd, cfg, seed, debias, spec,
                 n_folds(spec, data), "isc_log_lik")
}

## One ISC generated-quantities run and the replicate combination. Shared
## by [isc_log_lik()] (the draws of a fit) and [isc_log_lik_upars()]
## (constrained rows of moment matching). Returns the `S x N_1` matrix of
## [isc_log_lik()], with the same `"isc"` attribute.
#' @noRd
.lb_isc_run_gq <- function(model, fp_draws, n_chains, sd, cfg, seed, debias,
                           spec, nf, who) {
  ## `generate_quantities()` does not accept `$sample()`'s
  ## `show_messages` / `show_exceptions` on every cmdstanr version, so
  ## they are not passed here.
  ## `sig_figs` keeps the precision of the cell in the output CSV of
  ## the pass; `fp_draws` goes in as a draws object, which cmdstanr
  ## writes at the round-trip precision of `data.table::fwrite()`.
  gq <- model$generate_quantities(fitted_params = fp_draws, data = sd,
                                  seed = seed, parallel_chains = n_chains,
                                  sig_figs = .lb_gq_sig_figs(spec))
  get_m <- function(v) unclass(posterior::as_draws_matrix(
    gq$draws(v, format = "matrix")))
  log_la <- get_m("log_lik_g_la")
  s <- nrow(log_la)
  n1 <- ncol(log_la)
  ## `isc_rep` is a Stan `matrix[N_1, R_med]`: a draws-matrix column
  ## arrives in column-major order, so element (draw, g, r) is at
  ## column `g + N_1 * (r - 1)`. A wrong index gives no error at R = 1.
  rep_arr <- array(get_m("isc_rep"), c(s, n1, cfg$r))
  ess <- tryCatch(get_m("ess_isc"), error = function(e) NULL)
  comb <- isc_combine_replicates(rep_arr, ess, cfg, debias)
  m <- comb$log_lik
  ## Width assertion: the shell emits one column per GROUP, and a LOGO
  ## fold is a group, so a mismatch would index the wrong fold.
  if (ncol(m) != nf)
    stop(sprintf(paste0("%s(%s): log_lik_g_isc has %d columns, the ",
                        "cell has %d folds"), who, spec$id, ncol(m), nf))
  dimnames(m) <- list(NULL, colnames(log_la))
  attr(m, "isc") <- list(
    raw = comb$raw, laplace = log_la, s2 = comb$s2, debias = comb$kind,
    k_isc = tryCatch(get_m("k_isc"), error = function(e) NULL),
    k_isc_pooled = tryCatch(get_m("k_isc_pooled"), error = function(e) NULL),
    ess_isc = ess)
  m
}

#' Corrected integrated log-likelihood of one fold at unconstrained rows
#'
#' The ISC counterpart of [integrated_log_lik_upars()], for moment
#' matching on the corrected fold log-likelihood (`psis_mm_int_la_isc`).
#' The returned function constrains the rows with the full fit
#' (`fit$constrain_variables()`), keeps the variables of the ISC shell's
#' `parameters` block in the shell's order, and runs the shell as
#' standalone generated quantities. It returns column `fold` of the
#' corrected matrix, with the replicate debias of `psis_int_la_isc`
#' (`debias = "log"`).
#'
#' The shell's `parameters` block holds the brms parameters and the
#' per-group latents `r_1_*` (the warm start of the Laplace solve). The
#' full fit has `r_1_*` as transformed parameters, so the constrained
#' rows carry them, and they follow the moment-matching transformation of
#' the non-centered parameters.
#'
#' When the shell declares `isc_group`, a call corrects the held-out
#' group only (a LOGO fold is a group), as `brute_int_la_isc` does. Every
#' call uses the seed of the full fit, and a re-run of the rep gives the
#' same values. CmdStan uses one random-number stream for all rows of a
#' call, so row `s` gets the same inner random numbers in two calls with
#' the same rows and the same mask. A mask that removes rows changes the
#' random numbers of the rows after them. A call with one group does not
#' reproduce the values of the full pass of [isc_log_lik()], which
#' draws the random numbers of all groups in turn; `psis_mm_int_la_isc`
#' therefore starts moment matching from this function at the original
#' rows.
#'
#' Rows where `mask` is `FALSE` are not sent to the generated quantities
#' and get the value 0, as in [integrated_log_lik_upars()].
#'
#' Cost: one CmdStan `generate_quantities` run per call, against the rows
#' in `mask`.
#'
#' @param ad Adapter, see [adapter_for()].
#' @param spec Cell id or registry entry.
#' @param bundle The full-fit bundle; `$fit` must still be available.
#' @param fold Fold id (the group of a LOGO fold).
#' @param config ISC configuration (defaults from the registry, as in
#'   [isc_log_lik()]).
#' @param seed Optional GQ seed; the default is the seed of the full fit.
#' @return A function `(upars, mask = NULL)` that returns a numeric
#'   vector of length `nrow(upars)`.
#' @export
isc_log_lik_upars <- function(ad, spec, bundle, fold, config = list(),
                              seed = NULL) {
  spec <- resolve_model(spec)
  who <- "isc_log_lik_upars"
  path <- isc_stan_file(spec)
  if (is.null(bundle$fit))
    stop(sprintf(paste0("%s(%s): the full-fit bundle has no CmdStanMCMC ",
                        "(fit is NULL), so constrain_variables() cannot map ",
                        "the unconstrained rows back."), who, spec$id))
  data <- ad$load_data(spec)
  nf <- n_folds(spec, data)
  fold <- suppressWarnings(as.integer(fold))
  if (length(fold) != 1L || is.na(fold) || fold < 1L || fold > nf)
    stop(sprintf("%s(%s): fold %s outside 1:%d", who, spec$id,
                 paste(format(fold), collapse = " "), nf))
  group <- if ("isc_group" %in% stan_data_vars(path)) fold else 0L
  cfg <- .lb_isc_config(utils::modifyList(config %||% list(),
                                          list(isc_group = group)))
  .lb_isc_require_engine(cfg, spec, who)
  sd <- isc_standata(spec, cfg, ad$standata(spec, data, train_idx = NULL))
  pars <- isc_parameters(spec)
  model <- .lb_isc_compile(path, spec, who, "moment-matched rows")
  fit <- bundle$fit
  seed <- as.integer(seed %||% seed_for(spec, bundle$meta$rep_id %||% 1L,
                                        "full"))
  function(upars, mask = NULL) {
    upars <- as.matrix(upars)
    n <- nrow(upars)
    keep_rows <- if (is.null(mask)) rep(TRUE, n) else as.logical(mask)
    if (length(keep_rows) != n)
      stop(sprintf("%s(%s): mask has length %d, upars has %d rows", who,
                   spec$id, length(keep_rows), n))
    keep_rows[is.na(keep_rows)] <- FALSE
    out <- numeric(n)
    if (!any(keep_rows)) return(out)
    t0 <- Sys.time()
    con <- .lb_constrain_draws(fit, upars[keep_rows, , drop = FALSE])
    fp <- .lb_isc_upars_params(fit, con, pars, spec)
    m <- .lb_isc_run_gq(model, fp, 1L, sd, cfg, seed, "log", spec, nf, who)
    lb_log("%s %s fold %d: %d of %d rows, %s, %.1f s", who, spec$id, fold,
           sum(keep_rows), n,
           if (identical(cfg$isc_group, 0L)) "every group"
           else sprintf("group %d only", cfg$isc_group),
           as.numeric(difftime(Sys.time(), t0, units = "secs")))
    out[keep_rows] <- as.numeric(m[, fold])
    out
  }
}

## The shell's `parameters` block from constrained rows, as a draws
## matrix in the order of the block (the order [isc_log_lik()] uses).
## [.lb_gq_fitted_params()] gives Stan's column names and keeps the
## order of the fit; this step reorders the variables to the order of
## `pars` and stops when one of them is missing.
#' @noRd
.lb_isc_upars_params <- function(fit, con, pars, spec) {
  x <- .lb_gq_fitted_params(fit, con, pars)
  vars <- posterior::variables(x)
  base <- sub("\\[.*$", "", vars)
  miss <- setdiff(pars, base)
  if (length(miss))
    stop(sprintf(paste0("isc_log_lik_upars(%s): the constrained rows have no ",
                        "values for %s, which %s declares as parameters"),
                 resolve_model(spec)$id, paste(miss, collapse = ", "),
                 basename(isc_stan_file(spec))))
  posterior::subset_draws(x, variable = vars[order(match(base, pars))])
}

# ── The corrected matrix of one bundle ─────────────────────────────────

## The ISC pass of one bundle, memoized under `key`. The four ISC
## methods differ only in the bundle, the key, the seed, the group and
## the replicate combination; [isc_log_lik()] tabulates the four sets.
#' @noRd
.lb_isc_gq_bundle <- function(ad, spec, bundle, cfg, memo, key, seed,
                              group = NULL, debias = c("log", "none"),
                              who = "isc_log_lik", bundle_kind = "fit") {
  debias <- match.arg(debias)
  memo_get(memo, key,
           function() isc_log_lik(ad, spec, bundle, cfg, seed = seed,
                                  group = group, debias = debias, who = who,
                                  bundle_kind = bundle_kind))
}

## The memo key of the full-fit ISC pass. The registry configuration has
## the key `isc_log_lik`. Another configuration (a sweep override of
## `psis_int_la_isc`) has a key with its values, so the pass of one
## configuration never serves a method that uses another. The key has no
## fold id, so [memo_purge_fold()] keeps it.
#' @noRd
.lb_isc_full_key <- function(cfg) {
  f <- c("mis", "qmc", "r", "nu", "chains", "split", "splitvar", "split_r",
         "isc_group")
  def <- .lb_isc_config(list())
  if (identical(cfg[f], def[f])) return("isc_log_lik")
  sprintf("isc_log_lik_cfg_%s",
          paste(vapply(f, function(nm) format(cfg[[nm]]), character(1)),
                collapse = "_"))
}

## The paths that read every column of the corrected matrix refuse a
## per-group pass. With `isc_group > 0` every column but one is NaN, so
## the outer PSIS step and the MixIS closed form would read NaN and
## report NA for every other fold. Only `brute_int_la_isc` corrects one
## group, and it reads only that group's column.
#' @noRd
.lb_isc_require_all_groups <- function(cfg, spec, who) {
  if (identical(cfg$isc_group, 0L)) return(invisible(TRUE))
  stop(sprintf(paste0("%s(%s): config$isc_group is %d. %s reads every column ",
                      "of the corrected matrix, so its pass must correct every ",
                      "group; set isc_group = 0. Only brute_int_la_isc ",
                      "corrects one group, the held-out one."),
               who, resolve_model(spec)$id, cfg$isc_group, who))
}

# ── The estimator ──────────────────────────────────────────────────────

## `psis_int_la_isc`: PSIS-LOGO on the corrected per-draw marginal.
##
## The correction changes the outer importance weights, so `k` here is a
## different number from `k_psis_int_la` and not a relabeled copy of it
## (verbagg: 1.14 -> 0.79). `la_isc_engine_used` is the artifact check:
## an audit checks the engine column, never `EXIT = 0`. It is constant
## `"stan"` in this package because there is no other engine and no
## fallback.
#' @noRd
est_psis_int_la_isc <- function(ad, spec, full, fold, config, rep_id, sampling,
                                memo) {
  spec <- resolve_model(spec)
  cfg <- .lb_isc_config(config)
  who <- "est_psis_int_la_isc"
  .lb_isc_require_engine(cfg, spec, who)
  ## The outer PSIS step reads every column, so the pass must correct
  ## every group.
  .lb_isc_require_all_groups(cfg, spec, who)
  ## Cell availability before the fit check: on a cell with no shell the
  ## method does not exist at all, and that is the more useful message.
  isc_stan_file(spec)
  .lb_int_require_fit(full, spec, "psis_int_la_isc",
                      "the split-RQMC ISC generated-quantities pass")
  ## `seed = NULL`: the pass takes the seed of the full fit from the
  ## bundle's own rep id ([isc_log_lik()]).
  m <- .lb_isc_gq_bundle(ad, spec, full, cfg, memo, .lb_isc_full_key(cfg),
                         NULL, who = who, bundle_kind = "full fit")
  fold <- as.integer(fold)
  if (is.na(fold) || fold < 1L || fold > ncol(m))
    stop(sprintf("est_psis_int_la_isc(%s): fold %s outside 1:%d", spec$id,
                 format(fold), ncol(m)))
  n_ch <- .lb_n_chains(sampling, full)
  d <- psis_elpd_fold(m[, fold], n_chains = n_ch)
  ## The cell-total IJ MCSE, on the corrected matrix and its own PSIS
  ## weights. Measured at 100 reps, the IJ / realized-SD ratio is
  ## 0.95-1.01, against 0.67-0.78 for the per-fold RSS.
  ij <- .lb_ij_cell_mcse(m, n_ch, "psis_int_la_isc", memo)
  ## The PSIS truncGPD bias predictor of the corrected column: the
  ## construction of `psis_int_la` (`.lb_int_psis_columns()`).
  .lb_assert_columns(list(elpd_psis_int_la_isc = as.numeric(d$elpd),
                          mcse_psis_int_la_isc = as.numeric(d$mcse),
                          mcse_psis_int_la_isc_loopkg = as.numeric(d$mcse_loopkg),
                          k_psis_int_la_isc = as.numeric(d$k),
                          mcse_psis_int_la_isc_ij = as.numeric(ij),
                          bias_jensen_truncgpd_psis_int_la_isc =
                            psis_truncgpd_bias(
                              m[, fold], n_ch,
                              log_weights = .lb_psis_fold_log_weights(d)),
                          la_isc_engine_used = "stan"),
                     "psis_int_la_isc")
}
