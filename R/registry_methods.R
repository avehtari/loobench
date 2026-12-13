## registry_methods.R --- METHOD_REGISTRY: one entry per estimator method.
##
## A method is an id, its configuration is data on the entry, and the
## columns that it must add to the per-fold frame are `columns` (read by
## `schema.R`). No method setting comes from the environment.  The
## methods are described in METHODS.md.

# ── Constants ──────────────────────────────────────────────────────────

#' Method families
#'
#' Estimator families recognized by [method_entry()]. One family per
#' estimator module in `R/est_*.R`, plus `"user"` for a user method
#' ([read_methods()]).
#'
#' @format Character vector.
#' @export
METHOD_FAMILIES <- c("psis", "mm", "mixis", "bridge", "brute",
                     "integrated", "user")

## The method selection keywords of `resolve_methods()`. They are not
## method ids, so a user method must not take one of these names.
.LB_METHOD_KEYWORDS <- c("headline", "reference")

#' Adapter classes
#'
#' The two adapter implementations a method can be valid on
#' ([adapter_stan()], [adapter_brms()]).
#'
#' @format Character vector.
#' @export
METHOD_CLASSES <- c("brms", "stan")

#' Fold kinds
#'
#' Cross-validation fold kinds a method can be valid on.
#'
#' @format Character vector.
#' @export
METHOD_FOLD_KINDS <- c("loo", "logo")

#' Shared intermediates a method can declare
#'
#' `needs` entries are memo keys computed once per fold by `run_task()`
#' plus the dispatch constraint `"all_folds"` (every fold of a rep in one
#' task, used by the IJ MCSE method).
#'
#' @format Character vector.
#' @export
METHOD_NEEDS <- c("log_lik", "fold_refit", "mixture_fit", "mixture_fit_bal",
                  "integrated_log_lik", "intpsis_fit", "marginal_fit",
                  "all_folds")

#' Development checkouts a method can declare
#'
#' The packages that [lb_load_dev_deps()] loads from source. A method
#' lists in `dev_deps` the checkouts that it calls. The sweep manifest
#' records the commit of each checkout, and a launch stops when it would
#' resume output made with another commit of a checkout that a method of
#' the cell declares.
#'
#' @format Character vector.
#' @export
METHOD_DEV_DEPS <- c("posterior", "iwmm")

#' Cell-level Stan roles a method can require
#'
#' The `programs` role names of [model_entry()]. A method that needs one
#' of these programs declares it in `requires_program`, and
#' [resolve_methods()] then refuses (explicit id) or excludes (keyword
#' `"headline"`) the method on a cell that does not ship that program.
#'
#' Without this check, `--methods headline` on `sleep_group` resolves
#' `psis_int_la_isc`, which has no shell on that cell, and the task
#' fails inside `isc_stan_file()` after the full fit has run.
#'
#' @format Character vector.
#' @export
METHOD_PROGRAM_ROLES <- c("mixis", "int", "isc", "marg")

#' Legal column-name prefixes for estimator output
#'
#' Every column an estimator returns must start with one of these, so a
#' column's role (point estimate, MCSE, Pareto-k diagnostic,
#' cross-density gap, bias predictor, MM-applied flag) is derivable from its
#' name alone.
#'
#' `gap_cvbridge` is the cross-density gap in nats, not a Pareto-k, and
#' `bias_jensen_truncgpd_brute` is the truncGPD
#' Jensen bias predictor that the moment-matching trigger of `brute_mm`
#' reads.  The `_sdiv` columns of the brute-force truncGPD pair divide the
#' variance by `S`; the default columns divide by `S relESS`.
#' `n_lp_inf_<id>` is the count of log-density evaluations that moment
#' matching mapped to `-Inf` (`psis_mm_int_<mode>`).
#' `rel_ess_truncgpd_<id>` is the relESS of a brute-force truncGPD pair:
#' the default MCSE is the `_sdiv` MCSE divided by its square root.
#' `dcheck_ratio_<id>` is the ratio of the sample derivative to the
#' expected derivative of a CV bridge fixed point; the fold MCSE is the
#' `mean(d)` form divided by it, and a value that is NA or not positive
#' gives an NA fold MCSE.
#'
#' @format Character vector.
#' @export
METHOD_COLUMN_PREFIXES <- c("elpd_", "mcse_", "k_", "k_w_", "k_F_",
                            "gap_", "bias_", "mm_", "la_isc_", "n_lp_inf_",
                            "rel_ess_", "dcheck_ratio_")

## The default ISC configuration (METHODS.md §8.6): 64 IS points per
## estimate, rank-1 lattice with tent transform, 2 random-shift
## replicates, two-piece split proposal with probe radius 3 SD, one GQ
## chain. The engine is Stan only: an unavailable engine is an error, and
## there is no silent R fallback.
##
## Five ISC methods use this one object: `psis_int_la_isc`,
## `brute_int_la_isc`, `mixis_int_la_isc` and `mixis_bal_int_la_isc` as
## their `config`, and `psis_mm_int_la_isc` through
## `METHOD_REGISTRY$psis_int_la_isc$config`. So their inner correction is
## always the same. `.lb_isc_config()` reads it through
## `METHOD_REGISTRY$psis_int_la_isc$config`.
#' @noRd
.LB_ISC_METHOD_CONFIG <- list(mode = "la", mis = 64L, qmc = 2L, nu = 0,
                              chains = 1L, r = 2L, split = 1L, splitvar = 2L,
                              split_r = 3, engine = "stan")

# ── Helpers ────────────────────────────────────────────────────────────

#' Late-bound reference to an estimator function
#'
#' Returns a closure with the estimator contract
#' (`est_<id>(ad, spec, full, fold, config, rep_id, sampling, memo)`,
#' returning the columns of the entry) that resolves `est_<id>` at call
#' time. The
#' indirection keeps `METHOD_REGISTRY` constructible regardless of the
#' order in which `R/registry_methods.R` and `R/est_*.R` are sourced, and
#' lets a new estimator module replace a stub without touching the
#' registry.
#'
#' @param id Method id; the estimator function must be named `est_<id>`.
#' @return A function `(ad, spec, full, fold, config, rep_id, sampling,
#'   memo)` that dispatches to `est_<id>`.
#' @export
#' @examples
#' f <- est_ref("psis")
#' is.function(f)
est_ref <- function(id) {
  if (!is.character(id) || length(id) != 1L || !nzchar(id))
    stop("est_ref(): `id` must be a single non-empty string")
  force(id)
  fn_name <- sprintf("est_%s", id)
  function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fn <- get(fn_name, mode = "function")
    fn(ad, spec, full, fold, config, rep_id, sampling, memo)
  }
}

#' Construct a METHOD_REGISTRY entry
#'
#' Validates and normalizes one method. Estimators must supply an
#' `estimate` function and a non-empty `columns` contract; composites
#' must supply `components` and a `rule` applied at assembly by
#' `compose_hybrids()`.
#'
#' @param id Method id as it appears in `inst/manifest/sweeps.csv` and in
#'   the audit tables.
#' @param family One of [METHOD_FAMILIES].
#' @param kind `"estimator"` (computed by a worker), `"composite"`
#'   (composed from other methods' columns at assembly) or `"derived"`
#'   (a second estimate that the component estimator writes in its own
#'   columns; the audit scores it and no sweep runs it).
#' @param estimate Estimator only: function
#'   `(ad, spec, full, fold, config, rep_id, sampling, memo)` returning a
#'   named list of scalars whose names are exactly `columns`.
#' @param columns Character vector of columns the method contributes to the
#'   per-fold frame. Each must start with one of
#'   [METHOD_COLUMN_PREFIXES].
#' @param classes Adapter classes the method is valid on; subset of
#'   [METHOD_CLASSES].
#' @param fold_kinds Fold kinds the method is valid on; subset of
#'   [METHOD_FOLD_KINDS].
#' @param config Named list of method parameters.
#' @param needs Character vector of shared intermediates; subset of
#'   [METHOD_NEEDS].
#' @param dev_deps Character vector of the development checkouts that the
#'   estimator calls; subset of [METHOD_DEV_DEPS]. A launch stops when it
#'   would resume a directory whose output was made with another commit
#'   of one of them (`lb_dev_dep_conflict()`).
#' @param requires_program Optional single [METHOD_PROGRAM_ROLES] role
#'   name. The method runs only on a cell whose entry declares
#'   `programs[[role]]`; [resolve_methods()] refuses an explicitly named
#'   id on a cell without it and excludes the method from the
#'   `"headline"` keyword.
#' @param cost `"fast"` or `"slow"`; sets the master's batch-size
#'   default. Forced to `"slow"` when `needs` contains `"fold_refit"`.
#' @param headline `FALSE` keeps an estimator out of the `"headline"`
#'   keyword. Such a method runs only when a sweep names its id.
#' @param components Composite: ids of the methods it is composed from.
#'   Derived row: the one estimator that writes its columns. A derived
#'   user row takes the scope of that estimator ([read_methods()]).
#' @param rule Composite only: function `(row)` returning the composite
#'   value for one assembled fold row.
#' @param description One-line human description.
#' @param flag Optional per-fold diagnostic rule for the audit:
#'   `NULL` (the audit applies its own rule for the method), one name of
#'   `columns` (the fold is flagged when that column is above the
#'   threshold 0.7), or a function `(df)` of the per-fold frame that
#'   returns `list(fired, keep, rule)`. `fired` and `keep` are logical
#'   vectors with one element per row of `df`, and `rule` is a string
#'   that names the rule in the audit report.
#' @param mcse_total Optional single name of `columns`: the column that
#'   holds the cell-total MCSE that the method computes itself, as one
#'   scalar repeated on every fold row of the rep. The audit then takes
#'   the cell-total MCSE of a rep from that column, with
#'   `mcse_source = "total"`, instead of the root sum of squares of the
#'   per-fold `mcse_<id>` values. It falls back to that sum when the
#'   column is absent, or has no finite value in a rep (`AUDIT.md`
#'   section 2.4). The built-in methods leave the field `NULL`; the
#'   audit knows their cell-total columns.
#' @return A list of class `loobench_method`.
#' @export
#' @examples
#' method_entry("demo",
#'              estimate = function(ad, spec, full, fold, config, rep_id,
#'                                  sampling, memo)
#'                list(elpd_demo = 0, mcse_demo = 0),
#'              columns = c("elpd_demo", "mcse_demo"), needs = "log_lik")
#' ## An entry whose estimator also reports the cell-total MCSE of the
#' ## rep. The audit reads that column once per rep.
#' method_entry("demo_t",
#'              estimate = function(ad, spec, full, fold, config, rep_id,
#'                                  sampling, memo)
#'                list(elpd_demo_t = 0, mcse_demo_t = 0,
#'                     mcse_demo_t_total = 0),
#'              columns = c("elpd_demo_t", "mcse_demo_t",
#'                          "mcse_demo_t_total"),
#'              needs = "log_lik", mcse_total = "mcse_demo_t_total")
method_entry <- function(id, family = "user",
                         kind = c("estimator", "composite", "derived"),
                         estimate = NULL,
                         columns,
                         classes = c("brms", "stan"),
                         fold_kinds = c("loo", "logo"),
                         config = list(),
                         needs = character(0),
                         dev_deps = character(0),
                         requires_program = NULL,
                         cost = c("fast", "slow"),
                         headline = TRUE,
                         components = NULL,
                         rule = NULL,
                         description = "",
                         flag = NULL,
                         mcse_total = NULL) {
  kind <- match.arg(kind)
  cost <- match.arg(cost)

  if (!is.character(id) || length(id) != 1L || !nzchar(id))
    stop("method_entry(): `id` must be a single non-empty string")
  if (!is.character(family) || length(family) != 1L ||
      !(family %in% METHOD_FAMILIES))
    stop(sprintf("method_entry(%s): `family` must be one of %s", id,
                 paste(METHOD_FAMILIES, collapse = ", ")))
  if (missing(columns) || !is.character(columns) || !length(columns))
    stop(sprintf("method_entry(%s): `columns` must be a non-empty character vector",
                 id))
  if (anyDuplicated(columns))
    stop(sprintf("method_entry(%s): duplicate column names: %s", id,
                 paste(unique(columns[duplicated(columns)]), collapse = ", ")))
  has_prefix <- vapply(columns,
                       function(nm) any(startsWith(nm, METHOD_COLUMN_PREFIXES)),
                       logical(1))
  bad_prefix <- columns[!has_prefix]
  if (length(bad_prefix))
    stop(sprintf("method_entry(%s): column(s) %s do not start with one of %s",
                 id, paste(bad_prefix, collapse = ", "),
                 paste(METHOD_COLUMN_PREFIXES, collapse = ", ")))
  if (!is.character(classes) || !length(classes) ||
      !all(classes %in% METHOD_CLASSES))
    stop(sprintf("method_entry(%s): `classes` must be a subset of %s", id,
                 paste(METHOD_CLASSES, collapse = ", ")))
  if (!is.character(fold_kinds) || !length(fold_kinds) ||
      !all(fold_kinds %in% METHOD_FOLD_KINDS))
    stop(sprintf("method_entry(%s): `fold_kinds` must be a subset of %s", id,
                 paste(METHOD_FOLD_KINDS, collapse = ", ")))
  if (!is.list(config))
    stop(sprintf("method_entry(%s): `config` must be a list", id))
  if (length(config) && is.null(names(config)))
    stop(sprintf("method_entry(%s): `config` must be a NAMED list", id))
  if (!is.character(needs) || !all(needs %in% METHOD_NEEDS))
    stop(sprintf("method_entry(%s): `needs` must be a subset of %s", id,
                 paste(METHOD_NEEDS, collapse = ", ")))
  if (!is.character(dev_deps) || !all(dev_deps %in% METHOD_DEV_DEPS))
    stop(sprintf("method_entry(%s): `dev_deps` must be a subset of %s", id,
                 paste(METHOD_DEV_DEPS, collapse = ", ")))
  if (!is.character(description) || length(description) != 1L)
    stop(sprintf("method_entry(%s): `description` must be a single string", id))
  ## `flag` names the per-fold diagnostic of the method for the audit. A
  ## string must be one of its own columns, so the rule reads a column
  ## that the estimator writes.
  if (!is.null(flag) && !is.function(flag)) {
    if (!is.character(flag) || length(flag) != 1L || is.na(flag))
      stop(sprintf(paste0("method_entry(%s): `flag` must be NULL, one name of ",
                          "`columns`, or a function (df)"), id))
    if (!(flag %in% columns))
      stop(sprintf("method_entry(%s): `flag` column %s is not in `columns` (%s)",
                   id, flag, paste(columns, collapse = ", ")))
  }
  ## `mcse_total` names the cell-total MCSE column of the method, so the
  ## audit reads a column that the estimator writes. The value is one
  ## scalar per rep; the audit takes it once per rep and does not sum it
  ## over folds.
  if (!is.null(mcse_total)) {
    if (!is.character(mcse_total) || length(mcse_total) != 1L ||
          is.na(mcse_total))
      stop(sprintf(paste0("method_entry(%s): `mcse_total` must be NULL or one ",
                          "name of `columns`"), id))
    if (!(mcse_total %in% columns))
      stop(sprintf(paste0("method_entry(%s): `mcse_total` column %s is not in ",
                          "`columns` (%s)"), id, mcse_total,
                   paste(columns, collapse = ", ")))
  }
  if (!is.null(requires_program) &&
      (!is.character(requires_program) || length(requires_program) != 1L ||
         !(requires_program %in% METHOD_PROGRAM_ROLES)))
    stop(sprintf(paste0("method_entry(%s): `requires_program` must be NULL or ",
                        "one of %s"), id,
                 paste(METHOD_PROGRAM_ROLES, collapse = ", ")))

  if (identical(kind, "estimator")) {
    if (!is.function(estimate))
      stop(sprintf("method_entry(%s): an estimator needs an `estimate` function",
                   id))
    if (!is.null(components) || !is.null(rule))
      stop(sprintf("method_entry(%s): `components`/`rule` are composite-only",
                   id))
  } else if (identical(kind, "derived")) {
    ## A derived row is scored by the audit from columns that its
    ## component estimator writes. It is never dispatched.
    if (is.null(components) || !is.character(components) || !length(components))
      stop(sprintf("method_entry(%s): a derived row needs `components`", id))
    if (!is.null(estimate) || !is.null(rule) || length(needs))
      stop(sprintf("method_entry(%s): a derived row has no `estimate`, `rule` or `needs`", id))
  } else {
    if (is.null(components) || !is.character(components) || !length(components))
      stop(sprintf("method_entry(%s): a composite needs `components`", id))
    if (!is.function(rule))
      stop(sprintf("method_entry(%s): a composite needs a `rule` function", id))
    if (!is.null(estimate))
      stop(sprintf("method_entry(%s): a composite must not have `estimate`", id))
    if (length(needs))
      stop(sprintf("method_entry(%s): a composite must not declare `needs`", id))
  }

  ## A fold refit is the expensive intermediate; a method that needs it is
  ## slow whatever the caller said.
  if ("fold_refit" %in% needs) cost <- "slow"

  if (!is.logical(headline) || length(headline) != 1L || is.na(headline))
    stop(sprintf("method_entry(%s): `headline` must be TRUE or FALSE", id))

  structure(list(id = id, kind = kind, family = family,
                 estimate = estimate, columns = columns,
                 classes = classes, fold_kinds = fold_kinds,
                 config = config, needs = needs, dev_deps = dev_deps,
                 requires_program = requires_program, cost = cost,
                 headline = headline,
                 components = components, rule = rule,
                 description = description, flag = flag,
                 mcse_total = mcse_total),
            class = "loobench_method")
}

.method_registry <- function(...) {
  entries <- list(...)
  ids <- vapply(entries, function(e) e$id, character(1))
  if (anyDuplicated(ids))
    stop(sprintf("METHOD_REGISTRY: duplicate id(s): %s",
                 paste(unique(ids[duplicated(ids)]), collapse = ", ")))
  names(entries) <- ids
  entries
}

# ── Registry ───────────────────────────────────────────────────────────

#' Method registry
#'
#' Named list of [method_entry()] objects, one per headline method
#' (METHODS.md §2). Estimator entries have the column
#' contract used by [schema_for()]; composite (`hyb_*`) entries have
#' `components` + `rule` and are composed at assembly.
#'
#' @format Named list of `loobench_method` entries, keyed by method id.
#' @export
METHOD_REGISTRY <- .method_registry(

  ## ── bridge (CV bridge sampling on the full fit) ────────────────────
  method_entry(
    id = "cvbridge", family = "bridge",
    estimate = est_ref("cvbridge"),
    ## `gap_cvbridge` is the cross-density gap in nats,
    ## `|median(l1) - median(l2)|`. It is not a Pareto-k, so it must not
    ## have a `k_` name; see `R/est_bridge.R` §"DIAGNOSTIC CONVENTION".
    ## `mcse_cvbridge` is the delta form with the sample derivative
    ## (`d_check`), `mcse_cvbridge_lognormal` the log-normal form of the
    ## same relative variance (a variant). `dcheck_ratio_cvbridge` is
    ## `d_check / mean(d)`; the `mean(d)` MCSE is `mcse_cvbridge *
    ## dcheck_ratio_cvbridge`. A ratio that is NA or not positive gives an
    ## NA MCSE ([.lb_bb_core()]). `mcse_cvbridge_ijfold` is the same fold
    ## MCSE with the `r_eff` of each side by chains: the IJ total of a
    ## cell with this fold only (a variant).
    columns = c("elpd_cvbridge", "mcse_cvbridge", "mcse_cvbridge_lognormal",
                "gap_cvbridge", "dcheck_ratio_cvbridge",
                "mcse_cvbridge_ijfold"),
    ## The bridge evaluates log_prob of the fold refit at both draw sets;
    ## it never reads log_lik. Hence fold_refit / slow.
    needs = "fold_refit",
    ## ij_mcse = TRUE adds the IJ cell-total MCSE and requires
    ## `needs = "all_folds"` (one task per rep). ij_draws = TRUE (with
    ## ij_mcse = TRUE) also writes the per-draw IJ sidecar
    ## ([ij_draws_sidecar_path()]) of `cvbridge` and `cvbridge_mmall`.
    ## mcse_gate / gap_wide: the thresholds of the bridge trust rule of
    ## the reference policy: a fold is "suspect" when the plain bridge is
    ## not finite, mcse >= mcse_gate, or the cross-density gap > gap_wide.
    config = list(ij_mcse = FALSE, ij_draws = FALSE, mcse_gate = 0.3,
                  gap_wide = 50),
    cost = "slow",
    description = "CV bridge sampling between full and fold posterior"),

  method_entry(
    id = "cvbridge_mmall", family = "bridge",
    estimate = est_ref("cvbridge_mmall"),
    ## Every MM method emits the logical `mm_<id>_applied`
    ## and the diagnostic that made the decision, so the audit can
    ## apply another threshold without a re-run.
    columns = c("elpd_cvbridge_mmall", "mcse_cvbridge_mmall",
                "mcse_cvbridge_mmall_lognormal",
                "gap_cvbridge_mmall", "dcheck_ratio_cvbridge_mmall",
                "mcse_cvbridge_mmall_ijfold", "mm_cvbridge_mmall_applied"),
    needs = "fold_refit",
    config = list(mcse_gate = 0.3, gap_wide = 50),
    cost = "slow",
    description = "CV bridge on a mean moment-matched fold proposal"),

  ## ── brute force (fold refits) ──────────────────────────────────────
  method_entry(
    id = "brute", family = "brute",
    estimate = est_ref("brute"),
    ## `k_brute` is the Pareto-k of the raw held-out per-draw
    ## likelihood. `bias_jensen_truncgpd_brute` and
    ## `mcse_truncgpd_brute` are the truncGPD pair of
    ## [truncgpd_mcse()]; they are stored because every method with a
    ## threshold rule emits the diagnostic that made the decision, so the
    ## audit can apply another threshold without a re-run.
    ## The `_hybrid` pair is the truncGPD pair at the hybrid bound: the
    ## bias predictor and the bias input of the moment-matching trigger
    ## of `brute_mm`. The truncGPD MCSE divides the variance by
    ## `S relESS` (relESS: the relative by-chain ESS of the likelihood
    ## values); the `_sdiv` columns are the same pair with the divisor `S`.
    ## `rel_ess_truncgpd_brute` is that relESS, so the default MCSE is
    ## `mcse_sdiv / sqrt(rel_ess)`.
    ## `k_truncgpd_brute` is the k of the dangerous-fold rule.
    ## `mcse_brute_lognormal` is the loo Eq. 6 variant of `mcse_brute`.
    columns = c("elpd_brute", "mcse_brute", "mcse_brute_lognormal", "k_brute",
                "bias_jensen_truncgpd_brute", "bias_jensen_truncgpd_brute_sdiv",
                "mcse_truncgpd_brute", "mcse_truncgpd_brute_sdiv",
                "bias_jensen_truncgpd_brute_hybrid",
                "bias_jensen_truncgpd_brute_hybrid_sdiv",
                "mcse_truncgpd_brute_hybrid", "mcse_truncgpd_brute_hybrid_sdiv",
                "k_truncgpd_brute",
                "rel_ess_truncgpd_brute"),
    needs = "fold_refit",
    cost = "slow",
    description = "Exact CV by refitting the model on the training set"),

  method_entry(
    id = "brute_mm", family = "brute",
    estimate = est_ref("brute_mm"),
    ## The first five columns are the checked result: the MM value where
    ## the moment-matching trigger fired and the post-MM check passed, the
    ## `brute` value
    ## elsewhere. The `*_brute_mmraw` columns are the unchecked MM value
    ## (the derived audit row `brute_mmraw`); the post-MM truncGPD pair
    ## and its k are NA on the folds where MM did not run. The audit reads
    ## the `brute` columns of the same arm for the other folds.
    columns = c("elpd_brute_mm", "mcse_brute_mm", "mcse_brute_mm_lognormal",
                "k_brute_mm", "mm_brute_mm_applied",
                "elpd_brute_mmraw", "mcse_brute_mmraw",
                "mcse_brute_mmraw_lognormal", "k_brute_mmraw",
                "bias_jensen_truncgpd_brute_mmraw",
                "bias_jensen_truncgpd_brute_mmraw_sdiv",
                "mcse_truncgpd_brute_mmraw", "mcse_truncgpd_brute_mmraw_sdiv",
                "k_truncgpd_brute_mmraw",
                "rel_ess_truncgpd_brute_mmraw"),
    needs = "fold_refit",
    ## The moment matching is `iwmm::moment_match()`.
    dev_deps = "iwmm",
    ## The moment-matching trigger: MM is applied when
    ## `|bias_jensen_truncgpd_brute_hybrid| > bias_gate` or
    ## `k_brute > k_gate`. A plain `k_brute > 0.7` rule
    ## flags too many folds: the truncGPD correction quantifies many
    ## `0.7 < k <= 1` folds as safe. Both constants are ad hoc.
    ## `loo_kf` is not a `brute_mm` parameter: the post-MM
    ## check uses `LB_BF_DEFAULTS$loo_kf` (0.7).
    config = list(bias_gate = 1, k_gate = 1),
    cost = "slow",
    description = "Fold refit plus IWMM correction (trigger and post-MM check)"),

  ## ── PSIS ───────────────────────────────────────────────────────────
  method_entry(
    id = "psis", family = "psis",
    estimate = est_ref("psis"),
    ## `mcse_psis_ij`: the covariance-aware cell-total IJ MCSE, a per-rep
    ## scalar repeated on every fold row (the per-fold RSS understates
    ## the cross-rep SD 1.4 to 2 times). `mcse_psis_loopkg`: the per-fold
    ## MCSE of the loo package, a comparison variant of `mcse_psis`.
    columns = c("elpd_psis", "mcse_psis", "mcse_psis_loopkg", "k_psis",
                "mcse_psis_ij", "bias_jensen_truncgpd_psis"),
    needs = "log_lik",
    ## On a LOGO cell the fold log-likelihood is the group sum, and
    ## the group effects are not integrated out (`psis_int_<m>` does
    ## that).
    fold_kinds = c("loo", "logo"),
    cost = "fast",
    description = "PSIS-LOO or PSIS-LOGO (group effects not integrated)"),

  ## ── moment matching ────────────────────────────────────────────────
  method_entry(
    id = "psis_mm", family = "mm",
    estimate = est_ref("psis_mm"),
    columns = c("elpd_psis_mm", "mcse_psis_mm", "mcse_psis_mm_loopkg",
                "k_psis_mm",
                "k_w_psis_mm", "k_F_psis_mm", "bias_jensen_truncgpd_psis_mm",
                "bias_jensen_truncgpd_psis_mm_wlik",
                "mm_psis_mm_applied"),
    needs = "log_lik",
    ## MM fires on folds with k_psis > k_threshold (loo::loo_moment_match).
    ## `tail_reff` is the PSIS tail length inside MM: "one" (r_eff = 1,
    ## the convention of every other PSIS value of the package) or "ess"
    ## (the ESS-based r_eff of the fold, loo's own rule). It changes the
    ## reported values, so the sweep manifest records it
    ## (`lb_sweep_method_settings()`).
    ## `ij_mcse = TRUE` adds the IJ cell-total MCSE in the IJ sidecar and
    ## requires every fold of the rep in one task (`R/est_mm.R`); it
    ## does not change the columns.
    config = list(k_threshold = 0.7, tail_reff = "one", ij_mcse = FALSE),
    cost = "fast",
    description = "PSIS with moment matching of the fold proposal"),

  ## ── mixture IS ─────────────────────────────────────────────────────
  method_entry(
    id = "mixis", family = "mixis",
    estimate = est_ref("mixis"),
    ## `k_mixis_common` is the Pareto-k of the common-u weights
    ## `u_s = 1 / m_s`. It is a per-rep scalar, repeated on every fold
    ## row, and it is the primary mixis trust diagnostic. `k_mixis` is
    ## secondary because the per-fold `v` weights are simplex-bounded.
    ## `mcse_mixis_total` is the joint per-rep cell-total MCSE
    ## ([mixis_total_mcse()]), also a scalar repeated on every fold row.
    ## The audit reads it with `mcse_cell_total = TRUE`; the per-fold RSS
    ## understates it by up to 3 times.
    columns = c("elpd_mixis", "mcse_mixis", "k_mixis", "k_mixis_common",
                "mcse_mixis_total", "bias_jensen_mixis"),
    needs = "mixture_fit",
    config = list(balanced = FALSE),
    cost = "fast",
    description = "Mixture importance sampling against the mixture fit"),

  method_entry(
    id = "mixis_bal", family = "mixis",
    estimate = est_ref("mixis_bal"),
    ## `k_mixis_bal_common` is the same common-u Pareto-k on the balanced
    ## mixture fit. `mcse_mixis_bal_total` is the cell-total predicted
    ## MCSE of the balanced variant, one scalar per rep: never
    ## quadrature-sum it over folds.
    columns = c("elpd_mixis_bal", "mcse_mixis_bal", "k_mixis_bal",
                "k_mixis_bal_common", "mcse_mixis_bal_total",
                "bias_jensen_mixis_bal"),
    needs = "mixture_fit_bal",
    ## Balanced alpha is method identity, not a switch.
    config = list(balanced = TRUE),
    cost = "fast",
    description = "Mixture IS with balanced alpha weights"),

  ## ── integrated ─────────────────────────────────────────────────────
  ##
  ## `requires_program` is the per-cell availability rule of this
  ## family: every method here runs a cell-specific Stan program, so the
  ## method exists only where the cell's entry declares that program.
  ## `resolve_methods()` refuses an explicitly named id on a cell without
  ## it, and excludes the method from the `"headline"` keyword, so a
  ## task cannot fail at call time after the full fit.
  method_entry(
    id = "psis_int_an", family = "integrated",
    estimate = est_ref("psis_int_an"),
    ## `mcse_psis_int_an_ij`: the PSIS-family cell-total IJ MCSE.
    columns = c("elpd_psis_int_an", "mcse_psis_int_an",
                "mcse_psis_int_an_loopkg", "k_psis_int_an",
                "mcse_psis_int_an_ij", "bias_jensen_truncgpd_psis_int_an"),
    needs = "integrated_log_lik",
    ## The `an` / `la` / `qu` variants are three modes of one program,
    ## `<cell>_*integrate_loo*.stan`, i.e. the `int` role; which modes
    ## it supports is `spec$integration`, checked in
    ## `integration_resolve()`. On a LOO cell the program emits one mode,
    ## and the method reads its per-observation `log_lik`.
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an"),
    cost = "fast",
    description = "Integrated PSIS (LOO or LOGO), analytic integration"),

  method_entry(
    id = "psis_int_la", family = "integrated",
    estimate = est_ref("psis_int_la"),
    ## `mcse_psis_int_la_ij`: the PSIS-family cell-total IJ MCSE.
    columns = c("elpd_psis_int_la", "mcse_psis_int_la",
                "mcse_psis_int_la_loopkg", "k_psis_int_la",
                "mcse_psis_int_la_ij", "bias_jensen_truncgpd_psis_int_la"),
    needs = "integrated_log_lik",
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la"),
    cost = "fast",
    ## The plain Laplace marginal is a comparison only (it shows the error
    ## that ISC corrects); the default is `psis_int_la_isc`.
    headline = FALSE,
    description = "Integrated PSIS (LOO or LOGO), Laplace approximation"),

  method_entry(
    id = "psis_int_qu", family = "integrated",
    estimate = est_ref("psis_int_qu"),
    ## `mcse_psis_int_qu_ij`: the PSIS-family cell-total IJ MCSE.
    columns = c("elpd_psis_int_qu", "mcse_psis_int_qu",
                "mcse_psis_int_qu_loopkg", "k_psis_int_qu",
                "mcse_psis_int_qu_ij", "bias_jensen_truncgpd_psis_int_qu"),
    needs = "integrated_log_lik",
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu"),
    cost = "fast",
    description = "Integrated PSIS (LOO or LOGO), quadrature"),

  ## ── integrated PSIS + moment matching ─────────────────────────────
  ##
  ## `R/est_mm.R`: `psis_mm` on the integrated fold log-likelihood. The
  ## log-likelihood at the perturbed draws is the integrate-loo program's generated
  ## quantities ([integrated_log_lik_upars()]), and a Stan domain
  ## exception of the log density maps to `-Inf`. The columns are those
  ## of `psis_mm` plus `n_lp_inf_<id>`, the count of log-density
  ## evaluations mapped to `-Inf`. There is no post-MM check variant. MM needs the full-fit
  ## object (unconstrained draws, `log_prob()`, `constrain_variables()`).
  ## The MM config is that of `psis_mm` (k_threshold, tail_reff) plus
  ## loo's defaults (max_iters, split, cov). `cost = "slow"`: MM on one fired
  ## fold can take hours, so the master splits a rep into fold batches
  ## and one task stays inside the SBATCH walltime. `ij_mcse = TRUE` adds
  ## the IJ cell-total MCSE in the IJ sidecar, as for `psis_mm`. It needs
  ## every fold of the rep in one task, so the fold batching stops and
  ## one task holds all MM folds of a rep: set the walltime for that.
  method_entry(
    id = "psis_mm_int_an", family = "integrated",
    estimate = est_ref("psis_mm_int_an"),
    columns = c("elpd_psis_mm_int_an", "mcse_psis_mm_int_an",
                "mcse_psis_mm_int_an_loopkg", "k_psis_mm_int_an",
                "k_w_psis_mm_int_an", "k_F_psis_mm_int_an",
                "bias_jensen_truncgpd_psis_mm_int_an",
                "bias_jensen_truncgpd_psis_mm_int_an_wlik",
                "mm_psis_mm_int_an_applied", "n_lp_inf_psis_mm_int_an"),
    needs = "integrated_log_lik",
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an", k_threshold = 0.7, max_iters = 30L,
                  split = TRUE, cov = TRUE, tail_reff = "one",
                  ij_mcse = FALSE),
    cost = "slow",
    description = "Integrated PSIS plus moment matching, analytic"),

  method_entry(
    id = "psis_mm_int_qu", family = "integrated",
    estimate = est_ref("psis_mm_int_qu"),
    columns = c("elpd_psis_mm_int_qu", "mcse_psis_mm_int_qu",
                "mcse_psis_mm_int_qu_loopkg", "k_psis_mm_int_qu",
                "k_w_psis_mm_int_qu", "k_F_psis_mm_int_qu",
                "bias_jensen_truncgpd_psis_mm_int_qu",
                "bias_jensen_truncgpd_psis_mm_int_qu_wlik",
                "mm_psis_mm_int_qu_applied", "n_lp_inf_psis_mm_int_qu"),
    needs = "integrated_log_lik",
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu", k_threshold = 0.7, max_iters = 30L,
                  split = TRUE, cov = TRUE, tail_reff = "one",
                  ij_mcse = FALSE),
    cost = "slow",
    description = "Integrated PSIS plus moment matching, quadrature"),

  method_entry(
    id = "psis_mm_int_la", family = "integrated",
    estimate = est_ref("psis_mm_int_la"),
    columns = c("elpd_psis_mm_int_la", "mcse_psis_mm_int_la",
                "mcse_psis_mm_int_la_loopkg", "k_psis_mm_int_la",
                "k_w_psis_mm_int_la", "k_F_psis_mm_int_la",
                "bias_jensen_truncgpd_psis_mm_int_la",
                "bias_jensen_truncgpd_psis_mm_int_la_wlik",
                "mm_psis_mm_int_la_applied", "n_lp_inf_psis_mm_int_la"),
    needs = "integrated_log_lik",
    requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la", k_threshold = 0.7, max_iters = 30L,
                  split = TRUE, cov = TRUE, tail_reff = "one",
                  ij_mcse = FALSE),
    cost = "slow",
    ## A comparison only; the default is `psis_mm_int_la_isc`.
    headline = FALSE,
    description = "Integrated PSIS plus moment matching, Laplace"),

  ## `psis_mm_int_la` on the corrected Laplace marginal of
  ## `psis_int_la_isc`: the pre-MM values are those of `psis_int_la_isc`,
  ## and the log-likelihood at the moment-matched rows is the cell's ISC
  ## shell ([isc_log_lik_upars()]). `config` holds the MM fields only, and
  ## the estimator refuses an ISC field there. The ISC configuration is
  ## `.LB_ISC_METHOD_CONFIG` through `METHOD_REGISTRY$psis_int_la_isc$config`:
  ## the field `split` has another meaning in the two configurations.
  ## `mode` names the integration mode for the tools that read it; the
  ## estimator does not use it. Only cells whose ISC shell declares
  ## `isc_group`: each MM step then corrects the held-out group only.
  method_entry(
    id = "psis_mm_int_la_isc", family = "integrated",
    estimate = est_ref("psis_mm_int_la_isc"),
    columns = c("elpd_psis_mm_int_la_isc", "mcse_psis_mm_int_la_isc",
                "mcse_psis_mm_int_la_isc_loopkg", "k_psis_mm_int_la_isc",
                "k_w_psis_mm_int_la_isc", "k_F_psis_mm_int_la_isc",
                "bias_jensen_truncgpd_psis_mm_int_la_isc",
                "bias_jensen_truncgpd_psis_mm_int_la_isc_wlik",
                "mm_psis_mm_int_la_isc_applied",
                "n_lp_inf_psis_mm_int_la_isc"),
    needs = "integrated_log_lik",
    requires_program = "isc",
    fold_kinds = "logo",
    config = list(mode = "la", k_threshold = 0.7, max_iters = 30L,
                  split = TRUE, cov = TRUE, tail_reff = "one",
                  ij_mcse = FALSE),
    ## Each MM step on a fired fold is one ISC pass on S rows of the
    ## held-out group, so a fold where MM runs is slow.
    cost = "slow",
    description = "psis_int_la_isc plus moment matching"),


  ## ── integrated brute force and integrated MixIS ───────────────────
  ##
  ## `R/est_integrated_cv.R`. The same integrate-loo program as
  ## `psis_int_*`, evaluated on other draws: the fold refit
  ## (`brute_int_<mode>`), the pure-marginal fold refit
  ## (`brute_marg`, pupil cells), or the mixture fits of `mixis` /
  ## `mixis_bal` (`mixis_int_<mode>`, `mixis_bal_int_<mode>`). Columns as
  ## `brute` and `mixis`. LOGO cells only (METHODS.md §8.8,
  ## §8.9, §8.10).
  ##
  ## Three further ids replace the integrate-loo program by the cell's
  ## ISC shell: `brute_int_la_isc`, `mixis_int_la_isc` and
  ## `mixis_bal_int_la_isc`. They declare `requires_program = "isc"` and
  ## share `.LB_ISC_METHOD_CONFIG` with `psis_int_la_isc`.
  method_entry(
    id = "brute_int_an", family = "integrated",
    estimate = est_ref("brute_int_an"),
    columns = c("elpd_brute_int_an", "mcse_brute_int_an",
                "mcse_brute_int_an_lognormal", "k_brute_int_an",
                "bias_jensen_truncgpd_brute_int_an",
                "bias_jensen_truncgpd_brute_int_an_sdiv",
                "mcse_truncgpd_brute_int_an", "mcse_truncgpd_brute_int_an_sdiv",
                "bias_jensen_truncgpd_brute_int_an_hybrid",
                "bias_jensen_truncgpd_brute_int_an_hybrid_sdiv",
                "mcse_truncgpd_brute_int_an_hybrid",
                "mcse_truncgpd_brute_int_an_hybrid_sdiv",
                "k_truncgpd_brute_int_an",
                "rel_ess_truncgpd_brute_int_an"),
    needs = "fold_refit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an"), cost = "slow",
    description = "Integrated brute force (fold refit + analytic marginal)"),

  method_entry(
    id = "brute_int_qu", family = "integrated",
    estimate = est_ref("brute_int_qu"),
    columns = c("elpd_brute_int_qu", "mcse_brute_int_qu",
                "mcse_brute_int_qu_lognormal", "k_brute_int_qu",
                "bias_jensen_truncgpd_brute_int_qu",
                "bias_jensen_truncgpd_brute_int_qu_sdiv",
                "mcse_truncgpd_brute_int_qu", "mcse_truncgpd_brute_int_qu_sdiv",
                "bias_jensen_truncgpd_brute_int_qu_hybrid",
                "bias_jensen_truncgpd_brute_int_qu_hybrid_sdiv",
                "mcse_truncgpd_brute_int_qu_hybrid",
                "mcse_truncgpd_brute_int_qu_hybrid_sdiv",
                "k_truncgpd_brute_int_qu",
                "rel_ess_truncgpd_brute_int_qu"),
    needs = "fold_refit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu"), cost = "slow",
    description = "Integrated brute force (fold refit + quadrature marginal)"),

  method_entry(
    id = "brute_int_la", family = "integrated",
    estimate = est_ref("brute_int_la"),
    columns = c("elpd_brute_int_la", "mcse_brute_int_la",
                "mcse_brute_int_la_lognormal", "k_brute_int_la",
                "bias_jensen_truncgpd_brute_int_la",
                "bias_jensen_truncgpd_brute_int_la_sdiv",
                "mcse_truncgpd_brute_int_la", "mcse_truncgpd_brute_int_la_sdiv",
                "bias_jensen_truncgpd_brute_int_la_hybrid",
                "bias_jensen_truncgpd_brute_int_la_hybrid_sdiv",
                "mcse_truncgpd_brute_int_la_hybrid",
                "mcse_truncgpd_brute_int_la_hybrid_sdiv",
                "k_truncgpd_brute_int_la",
                "rel_ess_truncgpd_brute_int_la"),
    needs = "fold_refit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la"), cost = "slow",
    ## A comparison only; the default is `brute_int_la_isc`.
    headline = FALSE,
    description = "Integrated brute force (fold refit + Laplace marginal)"),

  ## `brute_int_la` with the per-draw split-RQMC correction of the
  ## Laplace marginal. It needs the cell's ISC shell and not its
  ## integrate-loo program, so `requires_program` is `"isc"`. The pass on
  ## a fold refit corrects the held-out group only (`isc_group`), so the
  ## shell cost of one fold is one group and not `N_1` groups.
  method_entry(
    id = "brute_int_la_isc", family = "integrated",
    estimate = est_ref("brute_int_la_isc"),
    columns = c("elpd_brute_int_la_isc", "mcse_brute_int_la_isc",
                "mcse_brute_int_la_isc_lognormal", "k_brute_int_la_isc",
                "bias_jensen_truncgpd_brute_int_la_isc",
                "bias_jensen_truncgpd_brute_int_la_isc_sdiv",
                "mcse_truncgpd_brute_int_la_isc",
                "mcse_truncgpd_brute_int_la_isc_sdiv",
                "bias_jensen_truncgpd_brute_int_la_isc_hybrid",
                "bias_jensen_truncgpd_brute_int_la_isc_hybrid_sdiv",
                "mcse_truncgpd_brute_int_la_isc_hybrid",
                "mcse_truncgpd_brute_int_la_isc_hybrid_sdiv",
                "k_truncgpd_brute_int_la_isc",
                "rel_ess_truncgpd_brute_int_la_isc"),
    needs = "fold_refit", requires_program = "isc", fold_kinds = "logo",
    ## The ISC shells declare the brms data block (`N_1`, `J_1`, `Z_1_*`,
    ## `Xc`), so the method exists on brms cells only.
    classes = "brms",
    config = .LB_ISC_METHOD_CONFIG, cost = "slow",
    description = "Integrated brute force (fold refit + corrected Laplace marginal)"),

  method_entry(
    id = "brute_marg", family = "integrated",
    estimate = est_ref("brute_marg"),
    columns = c("elpd_brute_marg", "mcse_brute_marg",
                "mcse_brute_marg_lognormal", "k_brute_marg",
                "bias_jensen_truncgpd_brute_marg",
                "bias_jensen_truncgpd_brute_marg_sdiv",
                "mcse_truncgpd_brute_marg", "mcse_truncgpd_brute_marg_sdiv",
                "bias_jensen_truncgpd_brute_marg_hybrid",
                "bias_jensen_truncgpd_brute_marg_hybrid_sdiv",
                "mcse_truncgpd_brute_marg_hybrid",
                "mcse_truncgpd_brute_marg_hybrid_sdiv",
                "k_truncgpd_brute_marg",
                "rel_ess_truncgpd_brute_marg"),
    needs = "marginal_fit", requires_program = "marg", fold_kinds = "logo",
    classes = "brms", cost = "slow",
    description = "Brute force on the fold refit of the marginal model"),

  ## The CV bridge between the full-data and the leave-fold-out marginal
  ## posteriors, from the integrate-loo GQ matrices of the fold refit and
  ## of the full fit (the matrices of `brute_int_<m>` and `psis_int_<m>`).
  ## The columns are those of `cvbridge`, plus `n_lp_inf_<id>`, the number
  ## of draws with a non-finite marginal that the bridge leaves out. The
  ## audit scores it with the `cvbridge` trust rule. Not a headline method.
  ## `ij_mcse = TRUE` adds the IJ cell-total MCSE in the IJ sidecar. It
  ## needs every fold of the rep in one task, so one task holds every fold
  ## refit of a rep: set the walltime for that.
  method_entry(
    id = "cvbridge_int_an", family = "integrated",
    estimate = est_ref("cvbridge_int_an"),
    columns = c("elpd_cvbridge_int_an", "mcse_cvbridge_int_an",
                "mcse_cvbridge_int_an_lognormal", "gap_cvbridge_int_an",
                "dcheck_ratio_cvbridge_int_an", "n_lp_inf_cvbridge_int_an"),
    needs = c("fold_refit", "integrated_log_lik"), requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an", ij_mcse = FALSE), cost = "slow", headline = FALSE,
    description = "CV bridge between the marginal posteriors (analytic marginal)"),

  method_entry(
    id = "cvbridge_int_qu", family = "integrated",
    estimate = est_ref("cvbridge_int_qu"),
    columns = c("elpd_cvbridge_int_qu", "mcse_cvbridge_int_qu",
                "mcse_cvbridge_int_qu_lognormal", "gap_cvbridge_int_qu",
                "dcheck_ratio_cvbridge_int_qu", "n_lp_inf_cvbridge_int_qu"),
    needs = c("fold_refit", "integrated_log_lik"), requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu", ij_mcse = FALSE), cost = "slow", headline = FALSE,
    description = "CV bridge between the marginal posteriors (quadrature marginal)"),

  method_entry(
    id = "cvbridge_int_la", family = "integrated",
    estimate = est_ref("cvbridge_int_la"),
    columns = c("elpd_cvbridge_int_la", "mcse_cvbridge_int_la",
                "mcse_cvbridge_int_la_lognormal", "gap_cvbridge_int_la",
                "dcheck_ratio_cvbridge_int_la", "n_lp_inf_cvbridge_int_la"),
    needs = c("fold_refit", "integrated_log_lik"), requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la", ij_mcse = FALSE), cost = "slow", headline = FALSE,
    description = "CV bridge between the marginal posteriors (Laplace marginal)"),

  method_entry(
    id = "mixis_int_an", family = "integrated",
    estimate = est_ref("mixis_int_an"),
    columns = c("elpd_mixis_int_an", "mcse_mixis_int_an", "k_mixis_int_an",
                "k_mixis_int_an_common", "mcse_mixis_int_an_total",
                "bias_jensen_mixis_int_an"),
    needs = "mixture_fit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an"), cost = "fast",
    description = "Integrated mixture IS (analytic marginal)"),

  method_entry(
    id = "mixis_int_qu", family = "integrated",
    estimate = est_ref("mixis_int_qu"),
    columns = c("elpd_mixis_int_qu", "mcse_mixis_int_qu", "k_mixis_int_qu",
                "k_mixis_int_qu_common", "mcse_mixis_int_qu_total",
                "bias_jensen_mixis_int_qu"),
    needs = "mixture_fit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu"), cost = "fast",
    description = "Integrated mixture IS (quadrature marginal)"),

  method_entry(
    id = "mixis_int_la", family = "integrated",
    estimate = est_ref("mixis_int_la"),
    columns = c("elpd_mixis_int_la", "mcse_mixis_int_la", "k_mixis_int_la",
                "k_mixis_int_la_common", "mcse_mixis_int_la_total",
                "bias_jensen_mixis_int_la"),
    needs = "mixture_fit", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la"), cost = "fast",
    ## A comparison only; the default is `mixis_int_la_isc`.
    headline = FALSE,
    description = "Integrated mixture IS (Laplace marginal)"),

  ## `mixis_int_la` with the per-draw split-RQMC correction of the
  ## Laplace marginal on the mixture draws. It needs the cell's ISC shell
  ## (`requires_program = "isc"`) and the mixture fit that `mixis`
  ## already makes. The ISC pass over every group is the largest part of
  ## the work, unlike the integrate-loo pass, but it runs once per rep
  ## and each fold only reads its column. `cost = "fast"`, so the master
  ## keeps one task per rep: a task with a batch of folds would repeat
  ## the mixture fit and the pass.
  method_entry(
    id = "mixis_int_la_isc", family = "integrated",
    estimate = est_ref("mixis_int_la_isc"),
    columns = c("elpd_mixis_int_la_isc", "mcse_mixis_int_la_isc",
                "k_mixis_int_la_isc", "k_mixis_int_la_isc_common",
                "mcse_mixis_int_la_isc_total", "bias_jensen_mixis_int_la_isc"),
    needs = "mixture_fit", requires_program = "isc", fold_kinds = "logo",
    ## brms only, as `brute_int_la_isc`: the shell carries the brms data
    ## block.
    classes = "brms",
    config = .LB_ISC_METHOD_CONFIG, cost = "fast",
    description = "Integrated mixture IS (corrected Laplace marginal)"),

  method_entry(
    id = "mixis_bal_int_an", family = "integrated",
    estimate = est_ref("mixis_bal_int_an"),
    columns = c("elpd_mixis_bal_int_an", "mcse_mixis_bal_int_an",
                "k_mixis_bal_int_an", "k_mixis_bal_int_an_common",
                "mcse_mixis_bal_int_an_total", "bias_jensen_mixis_bal_int_an"),
    needs = "mixture_fit_bal", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "an"), cost = "fast",
    description = "Integrated mixture IS, balanced alpha (analytic marginal)"),

  method_entry(
    id = "mixis_bal_int_qu", family = "integrated",
    estimate = est_ref("mixis_bal_int_qu"),
    columns = c("elpd_mixis_bal_int_qu", "mcse_mixis_bal_int_qu",
                "k_mixis_bal_int_qu", "k_mixis_bal_int_qu_common",
                "mcse_mixis_bal_int_qu_total", "bias_jensen_mixis_bal_int_qu"),
    needs = "mixture_fit_bal", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "qu"), cost = "fast",
    description = "Integrated mixture IS, balanced alpha (quadrature marginal)"),

  method_entry(
    id = "mixis_bal_int_la", family = "integrated",
    estimate = est_ref("mixis_bal_int_la"),
    columns = c("elpd_mixis_bal_int_la", "mcse_mixis_bal_int_la",
                "k_mixis_bal_int_la", "k_mixis_bal_int_la_common",
                "mcse_mixis_bal_int_la_total", "bias_jensen_mixis_bal_int_la"),
    needs = "mixture_fit_bal", requires_program = "int",
    fold_kinds = c("loo", "logo"),
    config = list(mode = "la"), cost = "fast",
    ## A comparison only; the default is `mixis_bal_int_la_isc`.
    headline = FALSE,
    description = "Integrated mixture IS, balanced alpha (Laplace marginal)"),

  ## `mixis_bal_int_la` with the per-draw split-RQMC correction, on the
  ## balanced mixture fit. Same construction as `mixis_int_la_isc`.
  method_entry(
    id = "mixis_bal_int_la_isc", family = "integrated",
    estimate = est_ref("mixis_bal_int_la_isc"),
    columns = c("elpd_mixis_bal_int_la_isc", "mcse_mixis_bal_int_la_isc",
                "k_mixis_bal_int_la_isc", "k_mixis_bal_int_la_isc_common",
                "mcse_mixis_bal_int_la_isc_total",
                "bias_jensen_mixis_bal_int_la_isc"),
    needs = "mixture_fit_bal", requires_program = "isc", fold_kinds = "logo",
    ## brms only, as `brute_int_la_isc`: the shell carries the brms data
    ## block.
    classes = "brms",
    config = .LB_ISC_METHOD_CONFIG, cost = "fast",
    description = "Integrated mixture IS, balanced alpha (corrected Laplace marginal)"),

  method_entry(
    id = "psis_int_la_isc", family = "integrated",
    estimate = est_ref("psis_int_la_isc"),
    ## `mcse_psis_int_la_isc_ij`: the PSIS-family cell-total IJ MCSE, on
    ## the corrected per-draw matrix. `bias_jensen_truncgpd_psis_int_la_isc`:
    ## the PSIS truncGPD bias predictor of the corrected column, as for
    ## `psis_int_la`.
    columns = c("elpd_psis_int_la_isc", "mcse_psis_int_la_isc",
                "mcse_psis_int_la_isc_loopkg",
                "k_psis_int_la_isc", "mcse_psis_int_la_isc_ij",
                "bias_jensen_truncgpd_psis_int_la_isc",
                "la_isc_engine_used"),
    needs = "integrated_log_lik",
    ## The `*_la_isc_gq_ext.stan` shell contains the cell's own group
    ## log-likelihood and parameter block, so it cannot be shared between
    ## cells ([isc_stan_file()]). Six cells have one.
    requires_program = "isc",
    fold_kinds = "logo",
    ## The shared ISC configuration, `.LB_ISC_METHOD_CONFIG`.
    config = .LB_ISC_METHOD_CONFIG,
    ## `cost = "fast"`: the ISC pass runs once per rep on the full-fit
    ## draws, and each fold only reads its column. A task with a batch of
    ## folds would repeat the pass, so the master keeps one task per rep.
    cost = "fast",
    description = "psis_int_la plus per-draw split-RQMC IS correction"),

  method_entry(
    id = "psis_marg", family = "integrated",
    estimate = est_ref("psis_marg"),
    columns = c("elpd_psis_marg", "mcse_psis_marg", "mcse_psis_marg_loopkg",
                "k_psis_marg",
                "bias_jensen_truncgpd_psis_marg"),
    needs = "intpsis_fit",
    ## `poisson_vi_integrate.stan` plus `adapter_opts$marg_data`: the
    ## roaches cell only.
    requires_program = "marg",
    fold_kinds = "loo",
    config = list(mode = "an", reltol = 1e-4),
    cost = "fast",
    description = "PSIS-LOO on a fitted marginal model (roaches reference)"),

  method_entry(
    id = "mlbridge_marg", family = "integrated",
    estimate = est_ref("mlbridge_marg"),
    columns = c("elpd_mlbridge_marg", "mcse_mlbridge_marg",
                "mcse_mlbridge_marg_lognormal"),
    needs = "marginal_fit",
    ## `<cell>_marginal_w.stan`: the two pupil cells only.
    requires_program = "marg",
    fold_kinds = "logo",
    classes = "brms",
    cost = "slow",  # marginal-model refit per fold
    description = "Bridge sampling of the log marginal likelihoods of the marginal fits"),

  method_entry(
    id = "cvbridge_marg", family = "integrated",
    estimate = est_ref("cvbridge_marg"),
    ## `gap_cvbridge_marg`: the cross-density gap of the component that gave the
    ## reported value, in nats (as `gap_cvbridge`). The audit flag reads it.
    columns = c("elpd_cvbridge_marg", "mcse_cvbridge_marg",
                "mcse_cvbridge_marg_lognormal", "gap_cvbridge_marg",
                "dcheck_ratio_cvbridge_marg", "mm_cvbridge_marg_applied"),
    needs = "marginal_fit",
    ## Same two marginal fits as `mlbridge_marg`, bridged against each
    ## other instead of against a normal proposal.
    requires_program = "marg",
    fold_kinds = "logo",
    ## `mm_modes`: which MM component is computed. `mcse_gate` / `gap_wide`
    ## are the thresholds of the bridge trust rule, and they are `Inf`
    ## here. This method is the reference of `pupil_sigma_group`. The
    ## reference policy names the plain `elpd_between_intbb` as that
    ## reference, and the MM-mean rescue on the integrated posterior is
    ## measured as harmful there (cross-rep sd 10.7 against 0.83). Both
    ## thresholds at `Inf` disable the rescue, so
    ## `mm_cvbridge_marg_applied` is always FALSE. The column stays, so
    ## the audit can see that the rescue was off rather than absent.
    config = list(mm_modes = "mean", mcse_gate = Inf, gap_wide = Inf),
    ## brms only, as the other two `marg` methods: `marginal_standata()`
    ## reads the brms names `N_1`, `N` and `weights`.
    classes = "brms",
    cost = "slow",  # marginal-model refit per fold
    description = "CV bridge between the full and fold marginal posteriors"),

  ## ── derived rows (scored by the audit, never dispatched) ───────────
  method_entry(
    id = "brute_mmraw", family = "brute", kind = "derived",
    components = "brute_mm",
    columns = "elpd_brute_mmraw",
    cost = "slow",
    description = "brute_mm without the post-MM check (audit row)"),

  ## ── composites (composed at assembly, never dispatched) ────────────
  method_entry(
    id = "cvbridge_mm", family = "bridge", kind = "composite",
    components = c("cvbridge", "cvbridge_mmall"),
    rule = function(row) {
      if (isTRUE(row$mm_cvbridge_mmall_applied)) row$elpd_cvbridge_mmall
      else row$elpd_cvbridge
    },
    columns = "elpd_cvbridge_mm",
    description = "Hybrid bridge reference composite; see REFERENCES.md")
)

# ── Accessors ──────────────────────────────────────────────────────────

#' Method ids in the registry
#'
#' @param kind Optional filter: `"estimator"`, `"composite"` or
#'   `"derived"`.
#' @return Character vector of method ids, in registry order.
#' @export
#' @examples
#' method_ids("composite")
method_ids <- function(kind = NULL) {
  reg <- .lb_method_set()
  ids <- names(reg)
  if (is.null(kind)) return(ids)
  kind <- match.arg(kind, c("estimator", "composite", "derived"))
  ids[vapply(reg, function(e) identical(e$kind, kind),
             logical(1))]
}

#' Columns that one method must return
#'
#' @param id Method id.
#' @return Character vector of column names.
#' @export
#' @examples
#' method_columns("psis")
method_columns <- function(id) {
  entry <- .lb_find_method(id)
  if (is.null(entry))
    stop(sprintf("method_columns(): unknown method id: %s",
                 paste(id, collapse = ", ")))
  entry$columns
}

#' Columns contributed by the composites among `ids`
#'
#' Composite columns are filled by `compose_hybrids()` at assembly, so
#' they are absent from the worker's per-fold schema
#' ([schema_for()]).
#'
#' @param ids Character vector of method ids (estimators and composites).
#' @return Character vector of composite column names, in order, deduped.
#' @export
#' @examples
#' composite_columns(c("psis", "cvbridge_mm"))
composite_columns <- function(ids) {
  if (!length(ids)) return(character(0))
  reg <- .lb_method_set()
  unknown <- setdiff(ids, names(reg))
  if (length(unknown))
    stop(sprintf("composite_columns(): unknown method id(s): %s",
                 paste(unknown, collapse = ", ")))
  comp <- Filter(function(e) identical(e$kind, "composite"),
                 reg[ids])
  unique(unlist(lapply(comp, function(e) e$columns), use.names = FALSE)) %||%
    character(0)
}

## "Did you mean `x`? " with the closest known id of each unknown id
## (edit distance at most 3), or "" when no id is that close.
#' @noRd
.lb_did_you_mean <- function(unknown, known) {
  sug <- vapply(unknown, function(u) {
    d <- utils::adist(u, known)[1L, ]
    if (min(d) <= 3) known[[which.min(d)]] else NA_character_
  }, character(1))
  sug <- unique(sug[!is.na(sug)])
  if (!length(sug)) return("")
  sprintf("Did you mean %s? ", paste(sprintf("`%s`", sug), collapse = ", "))
}

#' Resolve a method selection to dispatchable estimator ids
#'
#' Expands the keywords `"headline"` (every estimator valid on the
#' spec's class and fold kind) and `"reference"` (the cell's reference
#' method, `spec$reference$method`), expands composites to their
#' components, dedupes keeping first-seen order, and, when `spec` is
#' given, validates that every resolved estimator is declared valid on
#' `spec$class` and `spec$fold_kind`.
#'
#' A method with a `requires_program` role (the integrated family) is
#' handled asymmetrically on a cell that does not declare that role.
#' An explicitly named id is an error, because the caller asked for a
#' method the cell cannot run. The `"headline"` keyword excludes it
#' silently, because "headline" means "every method this cell has".
#' Both checks run before any fit, not as a call-time failure after the
#' full fit.
#'
#' @param ids Character vector of method ids and/or the keywords
#'   `"headline"` / `"reference"`.
#' @param spec Optional model-registry entry (`MODEL_REGISTRY[[cell]]`);
#'   required for the keywords and for class / fold-kind validation.
#' @return Character vector of estimator ids.
#' @export
#' @examples
#' resolve_methods("cvbridge_mm")
resolve_methods <- function(ids, spec = NULL) {
  if (!length(ids)) return(character(0))
  if (!is.character(ids))
    stop("resolve_methods(): `ids` must be a character vector")

  keywords <- .LB_METHOD_KEYWORDS
  reg <- .lb_method_set()
  unknown <- setdiff(ids, c(names(reg), keywords))
  if (length(unknown))
    stop(sprintf(paste0("resolve_methods(): unknown method id(s): %s. %s",
                        "method_ids() lists the method ids."),
                 paste(unknown, collapse = ", "),
                 .lb_did_you_mean(unknown, c(names(reg), keywords))))

  derived <- Filter(function(id) identical(reg[[id]]$kind, "derived"),
                    intersect(ids, names(reg)))
  if (length(derived))
    stop(sprintf(paste0("resolve_methods(): %s is a derived audit row, not a ",
                        "method; run %s, which writes its columns"),
                 paste(derived, collapse = ", "),
                 paste(unique(unlist(lapply(derived, function(id)
                   reg[[id]]$components))), collapse = ", ")))
  expanded <- unlist(lapply(ids, function(id) {
    if (identical(id, "headline")) return(.headline_ids(spec))
    if (identical(id, "reference")) return(.reference_ids(spec))
    e <- reg[[id]]
    if (identical(e$kind, "composite")) e$components else id
  }), use.names = FALSE)

  ## Components of composites may themselves be composites.
  out <- unlist(lapply(expanded, function(id) {
    e <- reg[[id]]
    if (identical(e$kind, "composite")) e$components else id
  }), use.names = FALSE)
  out <- unique(out %||% character(0))

  if (!is.null(spec)) {
    bad <- Filter(function(id) !.method_valid_for(id, spec), out)
    if (length(bad))
      stop(sprintf(paste0("resolve_methods(): method(s) %s are not valid on ",
                          "cell %s (class %s, fold_kind %s)"),
                   paste(bad, collapse = ", "),
                   spec$id %||% "<unnamed>", spec$class %||% "?",
                   spec$fold_kind %||% "?"))
    ## An explicitly named method whose Stan program the cell does not
    ## ship. `.headline_ids()` has already dropped these, so anything
    ## left was asked for by id (or through `"reference"`).
    no_stan <- Filter(function(id) !.method_program_for(id, spec), out)
    if (length(no_stan))
      stop(sprintf(paste0("resolve_methods(): method(s) %s need a program ",
                          "that cell %s does not declare (%s; the cell ",
                          "declares %s). Use the \"headline\" keyword to get ",
                          "the methods this cell does have."),
                   paste(no_stan, collapse = ", "),
                   spec$id %||% "<unnamed>",
                   paste(vapply(no_stan, function(id)
                     sprintf("%s needs \"%s\"", id,
                             reg[[id]]$requires_program),
                     character(1)), collapse = "; "),
                   if (length(spec$programs))
                     paste(names(spec$programs), collapse = ", ") else "none"))
    ## The held-out-group ISC methods also need the `isc_group` selector
    ## in the shell; without it every task stops after the full fit.
    no_sel <- Filter(function(id) !.method_isc_group_for(id, spec), out)
    if (length(no_sel))
      stop(sprintf(paste0("resolve_methods(): method(s) %s need the isc_group ",
                          "selector in the ISC shell of cell %s (%s), which ",
                          "does not declare it"),
                   paste(no_sel, collapse = ", "), spec$id %||% "<unnamed>",
                   basename(isc_stan_file(spec))))
  }
  out
}

.method_valid_for <- function(id, spec) {
  e <- .lb_find_method(id)
  cls <- spec$class %||% NULL
  fk  <- spec$fold_kind %||% NULL
  (is.null(cls) || cls %in% e$classes) &&
    (is.null(fk) || fk %in% e$fold_kinds)
}

## Does the cell declare the `programs` program this method needs?
## `TRUE` for every method without a `requires_program` role, and for
## every method when no `spec` is given.
.method_program_for <- function(id, spec) {
  e <- .lb_find_method(id)
  role <- e$requires_program %||% NULL
  if (is.null(role) || is.null(spec)) return(TRUE)
  if (!(role %in% names(spec$programs %||% list()))) return(FALSE)
  ## An integrated method with a fixed `config$mode` also needs that mode in
  ## the cell's `integration` field: the Stan program exists for every LOGO
  ## cell, but `sleep_group` emits `an` only while `gcse_bb_group` emits
  ## `qu` and `la`. Without this check, "headline" on sleep_group
  ## resolves psis_int_la/qu and every task fails.
  mode <- e$config$mode %||% NULL
  if (identical(role, "int") && !is.null(mode))
    return(mode %in% (spec$integration %||% character(0)))
  TRUE
}

## Does the cell have the mixture program this method needs? The MixIS
## methods (`needs` "mixture_fit" or "mixture_fit_bal") run only on a
## cell whose `adapter_opts$mixis_mode` is not "none"
## ([mixture_target()]). `TRUE` for every other method, and for every
## method when no `spec` is given.
.method_mixture_for <- function(id, spec) {
  needs <- .lb_find_method(id)$needs %||% character(0)
  if (is.null(spec) || !any(needs %in% c("mixture_fit", "mixture_fit_bal")))
    return(TRUE)
  !identical(spec$adapter_opts$mixis_mode %||% "none", "none")
}

## The ISC methods that correct the held-out group only, through the
## `isc_group` selector of the cell's ISC shell. Their estimators stop on
## a shell without it ([est_psis_mm_int_la_isc()], [est_brute_int_la_isc()]).
## The mixture ISC ids correct every group and need no selector.
.LB_ISC_GROUP_IDS <- c("psis_mm_int_la_isc", "brute_int_la_isc")

## Does the cell's ISC shell declare the `isc_group` selector that the
## method needs (`.LB_ISC_GROUP_IDS`)? `TRUE` for every other method, and
## when no `spec` is given or the cell has no ISC shell (then
## [.method_program_for()] decides). A missing shell file is an error.
.method_isc_group_for <- function(id, spec) {
  if (!(id %in% .LB_ISC_GROUP_IDS) || is.null(spec) ||
        !("isc" %in% names(spec$programs %||% list())))
    return(TRUE)
  "isc_group" %in% stan_data_vars(isc_stan_file(spec))
}

.headline_ids <- function(spec) {
  if (is.null(spec))
    stop("resolve_methods(): keyword \"headline\" needs a `spec`")
  ## The keyword selects the built-in methods only. A user method runs
  ## when the caller names its id.
  ids <- Filter(function(id) identical(METHOD_REGISTRY[[id]]$kind, "estimator"),
                names(METHOD_REGISTRY))
  ## An estimator with `headline = FALSE` runs only when a sweep names
  ## its id.
  ids <- Filter(function(id) !isFALSE(METHOD_REGISTRY[[id]]$headline), ids)
  ids <- Filter(function(id) .method_valid_for(id, spec), ids)
  ## "headline" is "every method this cell has", so a method whose Stan
  ## program the cell does not ship is excluded, not an error
  ## (`requires_program`).
  ids <- Filter(function(id) .method_program_for(id, spec), ids)
  ## The same for the MixIS methods on a cell without a mixture program
  ## (`adapter_opts$mixis_mode = "none"`): their fit would fail in every
  ## task.
  ids <- Filter(function(id) .method_mixture_for(id, spec), ids)
  ## The same for the methods of `.LB_ISC_GROUP_IDS` on a cell whose ISC
  ## shell has no `isc_group` selector: their estimators stop there.
  ids <- Filter(function(id) .method_isc_group_for(id, spec), ids)
  ## A cell may declare a narrower headline subset; honor it.
  ##
  ## `"all"` is the default of [model_entry()] and means "no
  ## restriction". It is not a method id, so it must be dropped before
  ## the intersection: `intersect(ids, "all")` is `character(0)`, so
  ## `resolve_methods("headline", spec)` would return nothing on every
  ## cell that declares `"all"`. A smoke test with an explicit method
  ## list does not show that defect.
  sup <- .lb_supported_ids(spec)
  if (length(sup)) ids <- intersect(ids, sup)
  ids
}

## The `methods_supported` subset of a cell, with `"all"` dropped and
## each composite replaced by its components. `character(0)` means no
## restriction. Shared by the keyword "headline" and the method table
## of [check_cell()].
.lb_supported_ids <- function(spec) {
  sup <- setdiff(spec$methods_supported %||% character(0), "all")
  unique(unlist(lapply(sup, function(id) {
    e <- METHOD_REGISTRY[[id]]
    if (is.null(e)) id else if (identical(e$kind, "composite")) e$components else id
  }), use.names = FALSE))
}

.reference_ids <- function(spec) {
  if (is.null(spec))
    stop("resolve_methods(): keyword \"reference\" needs a `spec`")
  ref <- spec$reference$method %||% NULL
  if (is.null(ref) || !length(ref))
    stop(sprintf("resolve_methods(): cell %s declares no reference method",
                 spec$id %||% "<unnamed>"))
  unknown <- setdiff(ref, names(.lb_method_set()))
  if (length(unknown))
    stop(sprintf("resolve_methods(): cell %s reference is not a method id: %s",
                 spec$id %||% "<unnamed>", paste(unknown, collapse = ", ")))
  unlist(lapply(ref, function(id) {
    e <- .lb_find_method(id)
    if (identical(e$kind, "composite")) e$components else id
  }), use.names = FALSE)
}
