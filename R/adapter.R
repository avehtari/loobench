## adapter.R --- the two-implementation adapter interface.
##
## There are two implementations, `stan` and `brms`. Both are
## [adapter_base()] with these five overrides: `n_obs()`, `standata()`,
## `extract_log_lik()`, `log_lik_upars()` and `p_bound()`. [adapter_brms()]
## overrides two more, `stan_source()` and `fit_sampling()`, for its
## generated-quantities log-likelihood path (seven in total).
## The shared members (`fit_full()`, `fit_fold()`, `log_lik_fold()`, ...)
## are in [adapter_base()].
##
## Only `R/folds.R` reads `fold_kind`. An adapter receives observation
## indices and does not read `spec$fold_kind`. An adapter also does not
## branch on `spec$id`; `spec$adapter_opts` declares the cell-specific
## behavior (`R/registry_models.R`).

## ── Mixture-IS target ─────────────────────────────────────────────────
##
## The mixture-IS proposal (`R/est_mixis.R`) is a second MCMC run on the
## full data, against the tilted target
##
##   q_mix(theta) ∝ p(theta | y) * sum_j alpha_j / p(y_j | theta)
##
## The entry declares which Stan program holds that `sum_j` term
## (`adapter_opts$mixis_mode`); the code does not infer it:
##
##   `"separate_stan"`  the cell ships a second program,
##                      `programs$mixis` (`<cell>_brms_wm.stan`,
##                      `<cell>_group_wm.stan`).  20 cells.
##   `"data_flag"`      the base program carries the mixture term behind
##                      its own `mixis` flag, so base and mixture are one
##                      file (`voice_horseshoe_w.stan` and the 7 stan
##                      cells).  `adapter_opts$mixture_stan` names it when
##                      it is not `spec$stan`.
##   `"none"`           the cell has no mixture program at all (the three
##                      `verbagg_m*` cells of the nested-model sequence).
##                      A mixture fit stops with an error and
##                      writes no NA column.
##
## Every mixture program reads `mixis` from `data`, including the
## `_wm.stan` files, so the patch is `mixis = 1L` in both modes; the
## adapters' `standata()` sets `0L` for the plain posterior
## (`adapter_stan.R`, `.lb_horseshoe_standata()`).

#' Stan source and standata patch of a cell's mixture-IS fit
#'
#' The resolution step of [adapter_base()]'s `fit_mixture()`, in a
#' separate function so that tests can check the choice without a
#' compile or a fit. The file section above describes the three
#' `adapter_opts$mixis_mode` values.
#'
#' With `alpha` the target becomes the balanced-alpha mixture, with
#' weight `alpha_j` on the term of fold `j`: `alpha_patch` is then
#' `TRUE` and the caller must compile the alpha-patched source
#' (`.lb_alpha_stan_file()`).
#'
#' @param spec Cell id or registry entry.
#' @param alpha `NULL` for standard mixture IS (`alpha_j = 1`), else a
#'   non-negative numeric vector with one weight per fold (per
#'   observation for a LOO cell, per group for a LOGO cell, which is the
#'   dimension of the mixture term in both programs).
#' @return A list with `mode`, `stan_file` (absolute path of the
#'   unpatched source), `standata_patch` (`mixis = 1L`, plus
#'   `mixis_alpha` when `alpha` is given) and `alpha_patch`.
#' @export
#' @examples
#' mixture_target("sleep")$mode
#' basename(mixture_target("Mh_data-Mh_model")$stan_file)
mixture_target <- function(spec, alpha = NULL) {
  spec <- resolve_model(spec)
  opts <- spec$adapter_opts %||% list()
  mode <- opts[["mixis_mode"]] %||% "none"
  if (identical(mode, "none"))
    stop(sprintf(paste0("mixture_target(%s): the cell declares ",
                        "adapter_opts$mixis_mode = \"none\", i.e. it has NO mixture-IS ",
                        "proposal program. mixis and mixis_bal cannot run on it; the ",
                        "cell supports %s."),
                 spec$id, paste(spec$methods_supported, collapse = ", ")))
  ## `[[` and not `$`: with `$`, a program role whose name only starts
  ## with `mixis` would answer for the absent `mixis` role.
  rel <- switch(
    mode,
    separate_stan = spec$programs[["mixis"]],
    data_flag     = opts[["mixture_stan"]] %||% spec$stan,
    stop(sprintf(paste0("mixture_target(%s): unknown adapter_opts$mixis_mode \"%s\" ",
                        "(expected separate_stan, data_flag or none)"),
                 spec$id, paste(format(mode), collapse = " "))))
  if (is.null(rel) || !nzchar(rel))
    stop(sprintf(paste0("mixture_target(%s): mixis_mode is \"%s\" but the entry declares ",
                        "no mixture source (programs: %s)"),
                 spec$id, mode,
                 paste(names(spec$programs) %||% "none", collapse = ", ")))
  path <- .lb_cell_path(spec, rel)
  if (!file.exists(path))
    stop(sprintf("mixture_target(%s): Stan source %s not found (looked at %s)",
                 spec$id, rel, path))
  patch <- list(mixis = 1L)
  if (!is.null(alpha)) {
    alpha <- as.numeric(alpha)
    if (!length(alpha) || any(!is.finite(alpha)) || any(alpha < 0))
      stop(sprintf(paste0("mixture_target(%s): alpha must be a non-empty, finite, ",
                          "non-negative vector (one weight per fold)"), spec$id))
    patch$mixis_alpha <- alpha
  }
  list(mode = mode, stan_file = path, standata_patch = patch,
       alpha_patch = !is.null(alpha))
}

## The alpha patch of a mixture-IS program, two edits in this order:
##   1. `log_sum_exp(-<llvar>)` -> `log_sum_exp(log(mixis_alpha) - <llvar>)`,
##      or, in a program with the stable form,
##      `mixis_term(<llvar>, rep_vector(0.0, <n>))` ->
##      `mixis_term(<llvar>, log(mixis_alpha))`
##   2. append `vector<lower=0>[<dim>] mixis_alpha;` after the data-block
##      `mixis` flag.
## The gsub must run first: the append shifts every line index after the
## flag, which makes the positions found in step 1 incorrect.
##
## The function reads `<llvar>` and `<dim>` from the source, so it works
## for `log_lik[N]` (LOO) and `log_lik_g_cond[N_1]` (LOGO). A replacement
## that matches nothing is an error. Otherwise the program stays
## unpatched (e.g. when the term has a factor, `log_sum_exp(-1 * v)`), and the fit
## samples the standard mixture under the balanced name.
#' @noRd
.lb_alpha_stan_source <- function(src_path) {
  lines <- readLines(src_path)
  ## The stable form `mixis_term(<llvar>, rep_vector(0.0, <dim>))` (a
  ## program-defined function, see `inst/stan/roaches_brms_wm.stan`)
  ## takes the log weights as its second argument.
  lp_pat <- paste0("mixis_term\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*,\\s*",
                   "rep_vector\\(\\s*0(\\.0)?\\s*,\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\)\\s*\\)")
  stable <- grep(lp_pat, lines)
  ## A comment line can name the written form, so only code counts.
  code <- sub("//.*$", "", lines)
  if (length(stable) &&
      any(grepl("log_sum_exp\\(\\s*-\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\)", code)))
    stop(sprintf(paste0(".lb_alpha_stan_source(%s): the program has both a ",
                        "mixis_term call and a `log_sum_exp(-<v>)` term; use one ",
                        "mixture term"), basename(src_path)))
  mt_pat <- if (length(stable)) lp_pat
            else "log_sum_exp\\(\\s*-\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*\\)"
  mt <- grep(mt_pat, lines)
  if (!length(mt))
    stop(sprintf(paste0(".lb_alpha_stan_source(%s): no `log_sum_exp(-<log_lik>)` ",
                        "or `mixis_term(<log_lik>, rep_vector(0.0, <n>))` ",
                        "mixture term; this is not a mixture-IS program"),
                 basename(src_path)))
  llvar <- regmatches(lines[mt[1L]], regexec(mt_pat, lines[mt[1L]]))[[1L]][2L]
  dpat <- sprintf("vector(<[^>]*>)?\\[([A-Za-z_][A-Za-z0-9_]*)\\]\\s+%s\\b", llvar)
  decl <- grep(dpat, lines)
  if (!length(decl))
    stop(sprintf(".lb_alpha_stan_source(%s): cannot find the declaration of %s",
                 basename(src_path), llvar))
  dim_name <- regmatches(lines[decl[1L]], regexec(dpat, lines[decl[1L]]))[[1L]][3L]
  mline <- grep("int<lower=0,\\s*upper=1>\\s*mixis;", lines)
  if (!length(mline))
    stop(sprintf(".lb_alpha_stan_source(%s): no data-block `mixis` flag",
                 basename(src_path)))
  if (length(stable)) {
    ## `mt` comes from the same pattern, so every line matches and
    ## `old` appears only in the error message below.
    vars <- unique(vapply(regmatches(lines[mt], regexec(mt_pat, lines[mt])),
                          `[`, "", 2L))
    if (length(vars) > 1L)
      stop(sprintf(paste0(".lb_alpha_stan_source(%s): the mixis_term calls use ",
                          "different vectors (%s); the program must have one ",
                          "mixture term"),
                   basename(src_path), paste(vars, collapse = ", ")))
    old <- "mixis_term(<log_lik>, rep_vector(0.0, <n>))"
    new <- "mixis_term(\\1, log(mixis_alpha))"
  } else {
    old <- sprintf("log_sum_exp(-%s)", llvar)
    new <- sprintf("log_sum_exp(log(mixis_alpha) - %s)", llvar)
  }
  hits <- 0L
  for (i in mt) {
    patched <- if (length(stable)) gsub(mt_pat, new, lines[i])
               else gsub(old, new, lines[i], fixed = TRUE)
    if (!identical(patched, lines[i])) hits <- hits + 1L
    lines[i] <- patched
  }
  if (hits == 0L)
    stop(sprintf(paste0(".lb_alpha_stan_source(%s): the mixture term is spelled ",
                        "differently from `%s`, so the alpha patch changed nothing. ",
                        "Refusing to compile an unpatched program under the balanced name."),
                 basename(src_path), old))
  append(lines,
         sprintf("  vector<lower=0>[%s] mixis_alpha;  // per-fold MixIS weights",
                 dim_name),
         after = mline[1L])
}

## A patched Stan source on disk, one file per process and per source:
## `<tempdir()>/<subdir>/<prefix><basename(src_path)>`. The file is
## written only when its content differs from `lines`, so
## `compile_model()`'s cache key (the normalized path) stays stable
## across reps in one daemon.
##
## `lines` is evaluated after the directory exists, so a patch function
## that stops leaves no file.
#' @noRd
.lb_dup_patched_stan_file <- function(src_path, subdir, prefix, lines) {
  dir <- file.path(tempdir(), subdir)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(dir, paste0(prefix, basename(src_path)))
  old <- if (file.exists(out)) readLines(out) else NULL
  if (!identical(old, lines)) writeLines(lines, out)
  out
}

## The alpha-patched mixture program on disk
## ([.lb_dup_patched_stan_file()]).
#' @noRd
.lb_alpha_stan_file <- function(src_path) {
  .lb_dup_patched_stan_file(src_path, "loobench_alpha_stan", "balpha_",
                            .lb_alpha_stan_source(src_path))
}

## ── Physical bound of a fold ──────────────────────────────────────────

## The family bound of one fold: the product of `brute_p_max()`
## (`R/diagnostics.R`) over the observations of the fold, which is the
## bound of `exp(log_lik_fold(bundle, obs))` for LOO and LOGO alike.
## Both `p_bound()` members use it ([adapter_stan()], `adapter_brms()`'s
## [.lb_brms_p_bound()]).
##
## Each caller keeps what differs: how it resolves the family, the
## response value it passes per observation (`y_at`), and the
## residual-SD quantile of the gaussian and student bound
## (`sigma_min_at`, `NULL` for no bound). A caller applies the cell's
## own bound ([.lb_cell_p_max()]) before it calls this function.
##
## The gaussian and student bound is an estimate from the residual-SD
## draws. A finite bound of these families has the attribute
## `p_max_soft = TRUE`; [.lb_bf_bounds()] reads it.
#' @noRd
.lb_dup_fold_p_bound <- function(fam, obs, y_at, sigma_min_at) {
  p <- prod(vapply(obs, function(i)
    brute_p_max(fam, y_at(i), sigma_min = sigma_min_at(i), n_g = 1L),
    numeric(1)))
  if (is.finite(p) && isTRUE(fam %in% c("gaussian", "student")))
    attr(p, "p_max_soft") <- TRUE
  p
}

## ── Base adapter ──────────────────────────────────────────────────────

#' The shared adapter implementation
#'
#' Returns the list of functions that every adapter is made of. Both
#' concrete adapters are this list with a few entries replaced:
#' [adapter_stan()] replaces `standata()`, `n_obs()` and the
#' log-likelihood path, [adapter_brms()] replaces those and the
#' Stan-source and sampler-argument members.
#'
#' # Overriding
#'
#' Pass the replacements in `overrides`. Each name must be a member of
#' the adapter (a name of the returned list, or `log_lik_upars()`, the
#' one member that the base does not implement); any other name is an
#' error, so a misspelled name cannot pass without effect. The function
#' installs the replacements before it returns the closures, so
#' `fit_full()` and `fit_fold()` call the replacement:
#'
#' ```r
#' adapter_stan <- function() adapter_base(list(standata = function(...) ...))
#' ```
#'
#' An assignment into the returned list (`ad$standata <- f`) does
#' not work: the internal calls keep using the base version, and
#' `fit_fold()` then fails with "standata: not implemented". Use
#' `overrides`.
#'
#' # The interface
#'
#' \describe{
#'   \item{`load_data(spec)`}{the cell data as shipped in
#'     `inst/extdata`, returned unchanged (a brms list or a Stan data
#'     list).}
#'   \item{`stan_source(spec, role = "base")`}{path of the cell's Stan
#'     file: `spec$stan` for `"base"`, else `spec$programs[[role]]`.}
#'   \item{`standata(spec, data, train_idx = NULL)`}{Stan data list for
#'     the full data (`NULL`) or for a training subset. Abstract here.}
#'   \item{`fit_full(spec, rep_id, sampling, data)`}{full fit.}
#'   \item{`fit_fold(spec, rep_id, fold, sampling, data)`}{refit without
#'     the observations of one fold.}
#'   \item{`fit_mixture(spec, rep_id, sampling, data, alpha)`}{the
#'     mixture-IS proposal fit, see [mixture_target()]. `meta$target` is
#'     `"mix"` and `diag$init_kind` feeds `fit_mix_init_kind`.}
#'   \item{`log_lik_upars(bundle, obs_idx)`}{a function
#'     `(upars, sum_obs = TRUE)` giving the fold's log-likelihood at
#'     unconstrained parameter rows. [adapter_brms()] and
#'     [adapter_stan()] provide it; the base does not.}
#'   \item{`n_obs(spec, data)`}{observation count.}
#'   \item{`extract_log_lik(bundle)`}{`S x N` matrix from the `log_lik`
#'     generated quantity, or `NULL`.}
#'   \item{`log_lik_fold(bundle, obs_idx)`}{length-`S` vector, summed
#'     over the observations of one fold.}
#'   \item{`p_bound(bundle, obs_idx)`}{the physical upper bound of the
#'     held-out likelihood `exp(log_lik_fold(bundle, obs_idx))` under the
#'     bundle's draws: `brute_p_max()` per observation, multiplied
#'     over a LOGO group. `Inf` in the base (no bound known).}
#'   \item{`unconstrain(bundle, draws = NULL)`}{`S x D` unconstrained
#'     draws.}
#'   \item{`log_density(bundle, upars)`}{joint log density at
#'     unconstrained parameter rows, with the Jacobian.}
#'   \item{`integrated_log_lik(bundle, spec, fold, mode)`}{a placeholder
#'     that stops; the estimators call the free function
#'     [integrated_log_lik()].}
#'   \item{`internal_member(name)`}{the member the internal calls
#'     resolve; [adapter_for()] uses it to reject a wrongly built adapter.}
#' }
#'
#' @param overrides Named list of functions that replace entries of the
#'   base implementation. Every name must be an adapter member, see
#'   "Overriding".
#' @return A named list of functions.
#' @export
#' @examples
#' ad <- adapter_base()
#' names(ad)
adapter_base <- function(overrides = list()) {
  self <- list()

  ## ── Data and Stan source ────────────────────────────────────────

  self$load_data <- function(spec) {
    spec <- resolve_model(spec)
    path <- .lb_cell_path(spec, spec$data)
    if (!file.exists(path))
      stop(sprintf("load_data(%s): cell data file not found (looked at %s)",
                   spec$id, path))
    readRDS(path)
  }

  ## The sampler arguments of a fit. The base returns them unchanged;
  ## the brms adapter sets 18 significant digits on the
  ## generated-quantities log-likelihood path.
  self$fit_sampling <- function(spec, sampling, data) sampling

  ## `data` is not used here; the brms adapter reads it to select the
  ## base program (a patched copy has the attribute `lb_include_dir`).
  self$stan_source <- function(spec, role = "base", data = NULL) {
    spec <- resolve_model(spec)
    rel <- if (identical(role, "base")) spec$stan else spec$programs[[role]]
    if (is.null(rel) || !nzchar(rel))
      stop(sprintf("stan_source(%s): no Stan source for role \"%s\"; the entry declares %s",
                   spec$id, role,
                   paste(c("base", names(spec$programs)), collapse = ", ")))
    path <- .lb_cell_path(spec, rel)
    if (!file.exists(path))
      stop(sprintf("stan_source(%s): Stan source %s not found (looked at %s)",
                   spec$id, rel, path))
    path
  }

  ## Abstract: a Stan data list is built differently per class, and that
  ## difference is the whole reason the adapter exists.
  self$standata <- function(spec, data, train_idx = NULL) {
    spec <- resolve_model(spec)
    stop(sprintf("standata(%s): not implemented in adapter_base; class %s must override it",
                 spec$id, spec$class))
  }

  self$n_obs <- function(spec, data) {
    spec <- resolve_model(spec)
    if (is.data.frame(data)) return(nrow(data))
    if (is.list(data) && is.data.frame(data$data)) return(nrow(data$data))
    stop(sprintf("n_obs(%s): cannot count observations of a %s; override n_obs",
                 spec$id, paste(class(data), collapse = "/")))
  }

  ## ── Fit sites ───────────────────────────────────────────────────

  ## The last two steps of every fit site: the bundle identity and the
  ## log-likelihood matrix.
  ##
  ## `meta` has one field order, because a stored bundle and the tests
  ## compare it; `extra` appends its fields after `seed`. `b$meta$seed`
  ## is the seed that `fit_one_target()` recorded.
  ##
  ## `b["log_lik"] <- list(...)` and not `b[["log_lik"]] <- ...`: the
  ## bundle contract keeps the element, with a NULL value, when the
  ## program has no `log_lik`, and only single-bracket assignment of a
  ## one-element list stores a NULL.
  ##
  ## `extract_log_lik()` runs after `meta`, because the brms R
  ## log-likelihood path resolves the cell and the family from the
  ## bundle (with the NA cell of `fit_one_target()`, `resolve_model()`
  ## fails).
  .lb_dup_bundle_finish <- function(b, spec, rep_id, target, extra = NULL) {
    b$meta <- list(cell = spec$id, rep_id = as.integer(rep_id),
                   target = target, S = posterior::ndraws(b$draws),
                   seed = b$meta$seed)
    for (nm in names(extra)) b$meta[[nm]] <- extra[[nm]]
    b["log_lik"] <- list(self$extract_log_lik(b))
    b
  }

  self$fit_full <- function(spec, rep_id, sampling,
                            data = self$load_data(spec)) {
    spec <- resolve_model(spec)
    sd <- self$standata(spec, data, train_idx = NULL)
    src <- self$stan_source(spec, "base", data)
    model <- compile_model(src, include_dir = attr(src, "lb_include_dir"))
    sampling <- self$fit_sampling(spec, sampling, data)
    b <- fit_one_target(model, sd, sampling, seed_for(spec, rep_id, "full"),
                        label = sprintf("%s rep%03d full", spec$id,
                                        as.integer(rep_id)))
    .lb_dup_bundle_finish(b, spec, rep_id, "full")
  }

  self$fit_fold <- function(spec, rep_id, fold, sampling,
                            data = self$load_data(spec)) {
    spec <- resolve_model(spec)
    fold <- as.integer(fold)
    train_idx <- setdiff(seq_len(self$n_obs(spec, data)),
                         fold_obs(spec, data, fold))
    sd <- self$standata(spec, data, train_idx = train_idx)
    src <- self$stan_source(spec, "base", data)
    model <- compile_model(src, include_dir = attr(src, "lb_include_dir"))
    sampling <- self$fit_sampling(spec, sampling, data)
    b <- fit_one_target(model, sd, sampling, seed_for(spec, rep_id, fold),
                        label = sprintf("%s rep%03d fold%04d", spec$id,
                                        as.integer(rep_id), fold))
    .lb_dup_bundle_finish(b, spec, rep_id, fold)
  }

  ## The mixture-IS proposal fit: one extra MCMC run per rep, on the
  ## full data, against the tilted target of [mixture_target()]. The
  ## standata gets `mixis = 1L`, and the balanced variant also gets
  ## `mixis_alpha` on the alpha-patched program.
  ##
  ## `diag$init_kind` is in the bundle, and the worker writes it to
  ## the `fit_mix_init_kind` key column (`KEY_COLUMNS`, `R/schema.R`).
  ## `meta$target = "mix"` marks the bundle as the mixture fit. Every fit
  ## site shares one init protocol, so the values are
  ## `fit_one_target()`'s `"pathfinder"` / `"random"`.
  self$fit_mixture <- function(spec, rep_id, sampling,
                               data = self$load_data(spec), alpha = NULL) {
    spec <- resolve_model(spec)
    tgt <- mixture_target(spec, alpha)
    if (!is.null(alpha)) {
      nf <- n_folds(spec, data)
      if (length(alpha) != nf)
        stop(sprintf(paste0("fit_mixture(%s): alpha has %d entries, the cell has %d ",
                            "folds; the mixture term has one alpha per fold"),
                     spec$id, length(alpha), nf))
    }
    sd <- self$standata(spec, data, train_idx = NULL)
    ## `modifyList()` keeps the attributes `brms_standata()` left on the
    ## list (`lb_cell`, `lb_family_name`), which `extract_log_lik()`
    ## reads below.
    sd <- utils::modifyList(sd, tgt$standata_patch)
    stan_file <- if (isTRUE(tgt$alpha_patch)) .lb_alpha_stan_file(tgt$stan_file)
                 else tgt$stan_file
    ## The patched copy is in a temporary directory, so the `#include`
    ## resolution must use the directory of the original source.
    model <- compile_model(stan_file,
                           include_dir = if (isTRUE(tgt$alpha_patch))
                             dirname(tgt$stan_file) else NULL)
    ## Seeds: [.lb_mixture_seed()] (`R/fit.R`). The balanced mixture is a
    ## different fit of the same rep and takes an offset. The ISC
    ## generated-quantities pass of `mixis_int_la_isc` reads the same
    ## function, so it corrects these draws under this seed.
    seed <- .lb_mixture_seed(spec, rep_id, isTRUE(tgt$alpha_patch))
    sampling <- self$fit_sampling(spec, sampling, data)
    b <- fit_one_target(model, sd, sampling, seed,
                        label = sprintf("%s rep%03d mix%s", spec$id,
                                        as.integer(rep_id),
                                        if (isTRUE(tgt$alpha_patch)) " balanced" else ""))
    ## `meta$alpha` is the weight vector of the Stan target (absent for
    ## the standard mixture). The estimator checks it against the alpha
    ## of its importance weights (`.lb_mixis_check_alpha()`).
    .lb_dup_bundle_finish(
      b, spec, rep_id, "mix",
      extra = if (isTRUE(tgt$alpha_patch))
                list(alpha = as.numeric(tgt$standata_patch$mixis_alpha)))
  }

  ## ── Log-likelihood ──────────────────────────────────────────────

  ## Default: read the `log_lik` generated quantity. Adapters whose Stan
  ## program has none override this with an R implementation.
  self$extract_log_lik <- function(bundle) {
    if (is.null(bundle$draws)) return(NULL)
    if (!"log_lik" %in% posterior::variables(bundle$draws,
                                             with_indices = FALSE))
      return(NULL)
    ll <- posterior::subset_draws(bundle$draws, variable = "log_lik")
    out <- unclass(posterior::as_draws_matrix(ll))
    ## Keep the variable names, drop the draw ids: an estimator indexes
    ## columns by observation, and a `draws` row name only makes every
    ## error message longer.
    dimnames(out) <- list(NULL, colnames(out))
    out
  }

  ## `obs_idx` are observation indices of one fold, as returned by
  ## `fold_obs()`. LOO gives one column, LOGO gives the group's columns;
  ## the sum over the group is the definition of the LOGO fold term.
  self$log_lik_fold <- function(bundle, obs_idx) {
    ll <- bundle$log_lik
    if (is.null(ll))
      stop("log_lik_fold: the bundle has no log_lik; call extract_log_lik first")
    obs_idx <- as.integer(obs_idx)
    if (length(obs_idx) == 0L)
      stop("log_lik_fold: obs_idx is empty")
    if (any(is.na(obs_idx)) || min(obs_idx) < 1L || max(obs_idx) > ncol(ll))
      stop(sprintf("log_lik_fold: obs_idx outside 1:%d", ncol(ll)))
    rowSums(ll[, obs_idx, drop = FALSE])
  }

  ## The physical bound of the brute-force summand (`R/diagnostics.R`
  ## `brute_p_max()`). The base knows no family, so it returns the
  ## fallback `Inf`; the truncGPD tail is then capped by `tau_M` and by the
  ## full-data bound only. [adapter_brms()] and [adapter_stan()] override
  ## it with per-family bounds.
  self$p_bound <- function(bundle, obs_idx) Inf

  ## ── Unconstrained space (bridge sampling, moment matching) ──────

  ## `as.matrix(fit$unconstrain_draws())` is incorrect: the default return is
  ## a draws_array of dim (iter, chain, var), and `as.matrix.array`
  ## collapses it to (iter*chain*var) x 1. Ask for the matrix format.
  self$unconstrain <- function(bundle, draws = NULL) {
    if (is.null(bundle$fit))
      stop("unconstrain: the bundle has no fit object (draws-only bundle)")
    ud <- if (is.null(draws)) bundle$fit$unconstrain_draws(format = "draws_matrix")
          else bundle$fit$unconstrain_draws(draws = draws, format = "draws_matrix")
    out <- unclass(posterior::as_draws_matrix(ud))
    if (!is.matrix(out)) out <- as.matrix(out)
    dimnames(out) <- list(NULL, colnames(out))
    out
  }

  ## cmdstanr 0.9 takes one unconstrained vector per call
  ## (`$log_prob(unconstrained_variables, jacobian)`), so the loop is
  ## here and not in every estimator. `jacobian = TRUE` is the bridge
  ## sampler's convention: the density must match the space of the
  ## draws.
  self$log_density <- function(bundle, upars) {
    if (is.null(bundle$fit))
      stop("log_density: the bundle has no fit object (draws-only bundle)")
    upars <- as.matrix(upars)
    apply(upars, 1L, function(u)
      bundle$fit$log_prob(unconstrained_variables = as.numeric(u),
                          jacobian = TRUE))
  }

  ## The gradient of the same density (with Jacobian) at each row of
  ## `upars`: a matrix of the same dimensions. One call per row, as for
  ## `log_density()`. A row where the call fails is NA, and one log line
  ## reports the count and the first message: a caller that uses the
  ## gradients (the hybrid bridge proposal) cannot see the NA rows in its
  ## result. A failure on every row is an error, because the result then
  ## carries no gradient at all.
  self$grad_log_density <- function(bundle, upars) {
    if (is.null(bundle$fit))
      stop("grad_log_density: the bundle has no fit object (draws-only bundle)")
    upars <- as.matrix(upars)
    n_bad <- 0L
    first_err <- NULL
    g <- t(apply(upars, 1L, function(u)
      tryCatch(as.numeric(bundle$fit$grad_log_prob(
                 unconstrained_variables = as.numeric(u), jacobian = TRUE)),
               error = function(e) {
                 n_bad <<- n_bad + 1L
                 if (is.null(first_err)) first_err <<- conditionMessage(e)
                 rep(NA_real_, ncol(upars))
               })))
    if (ncol(upars) == 1L) g <- t(g)
    dimnames(g) <- dimnames(upars)
    if (n_bad > 0L && n_bad == nrow(upars))
      stop(sprintf("grad_log_density: the gradient failed on all %d rows (%s)",
                   nrow(upars), first_err))
    if (n_bad > 0L)
      lb_log("grad_log_density: %d of %d rows are NA (%s)", n_bad,
             nrow(upars), first_err)
    g
  }

  ## ── Integrated log-likelihood: placeholder ──────────────────────

  self$integrated_log_lik <- function(bundle, spec, fold, mode) {
    stop("this adapter member has no integrated log-lik; call integrated_log_lik()")
  }

  ## Probe for `adapter_for()`. It returns the member that the internal
  ## calls resolve. A member that a caller assigns into the returned list
  ## later is a different object.
  self$internal_member <- function(name) self[[name]]

  ## Install the overrides before returning: the closures above resolve
  ## `self$...` when they run, so they use the replacements. Every name
  ## must be an adapter member, so a misspelled name is an error here
  ## and not a member that stays the base version. `log_lik_upars()` is
  ## a member of the interface that the base does not implement.
  if (length(overrides) > 0) {
    if (is.null(names(overrides)) || any(!nzchar(names(overrides))))
      stop("adapter_base: overrides must be a fully named list")
    members <- c(names(self), "log_lik_upars")
    unknown <- setdiff(names(overrides), members)
    if (length(unknown))
      stop(sprintf(paste0("adapter_base: override(s) %s are not adapter ",
                          "members; the members are %s"),
                   paste(unknown, collapse = ", "),
                   paste(members, collapse = ", ")))
    self[names(overrides)] <- overrides
  }
  self
}

## ── Dispatch ──────────────────────────────────────────────────────────

## An adapter built by assignment into the returned list keeps the
## abstract `standata()` on the path of `fit_fold()`. It fails only when
## a fit runs, which is on the cluster after the queue wait. This check
## needs no fit, and the message names the fix.
#' @noRd
.lb_check_adapter <- function(ad, class) {
  probe <- ad$internal_member
  if (!is.function(probe)) return(ad)
  internal <- tryCatch(probe("standata"), error = function(e) NULL)
  if (is.function(internal) &&
      identical(body(internal), body(adapter_base()$standata)))
    stop(sprintf(paste0(
      "adapter_for(%s): the adapter's INTERNAL standata() is still the abstract one.\n",
      "  Assigning into the returned list (ad$standata <- f) does not rebind the\n",
      "  calls inside fit_full() and fit_fold().\n",
      "  Build the adapter as adapter_base(list(standata = f, ...)) instead."),
      class))
  ad
}

#' The adapter of one model class
#'
#' The only supported way to get an adapter. Two classes exist, and the
#' registry constructor refuses any other value, so an unknown class
#' here is an error of the caller.
#'
#' The function checks the result. It rejects an adapter whose
#' `standata()` was assigned into the returned list and not passed as an
#' override; the message gives the fix. See [adapter_base()]
#' "Overriding".
#'
#' @param class `"brms"` or `"stan"`, i.e. `spec$class`.
#' @return The adapter list, see [adapter_base()].
#' @export
#' @examples
#' ad <- adapter_for("stan")
#' ad$n_obs(resolve_model("phase3"), list(N = 60L))
adapter_for <- function(class) {
  ad <- switch(class,
               brms = adapter_brms(),
               stan = adapter_stan(),
               stop(sprintf("adapter_for: unknown class %s (expected brms or stan)",
                            paste(format(class), collapse = " "))))
  .lb_check_adapter(ad, class)
}
