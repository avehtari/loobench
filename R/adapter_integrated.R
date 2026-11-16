## adapter_integrated.R --- the integrated-marginal code: which Stan
## program, which integration mode, which quadrature nodes, and the three
## fit sites the integrated estimators need.
##
## These are free functions outside the adapter objects. `R/adapter.R`,
## `R/adapter_brms.R` and `R/adapter_stan.R` define the adapter objects.
## `adapter_base()$integrated_log_lik()` is a placeholder that stops;
## the estimators call the free function [integrated_log_lik()]. Every
## function here takes the adapter as its first argument, so a call from
## an adapter member is one line.
##
## ── Two design choices ───────────────────────────────────────────────
##
## 1. The integrated log-likelihood comes from a standalone
##    generated-quantities pass on the full fit's draws. There is no
##    second MCMC fit of the integrate-loo program. The model block of
##    every integrate-loo program is the plain conditional model (the
##    marginalization is in `generated quantities`). Its `parameters`
##    block is identical to the cell's `<cell>_brms_w.stan`. Thus the GQ
##    pass gives the same estimand from the draws of the full fit, and
##    saves one full MCMC fit per rep.
##
## 2. Gauss-Hermite nodes come from [gauss_hermite_cached()], i.e. the
##    closed-form weights of `inst/stan/gauss_hermite.stanfunctions`.
##    Weights taken from the first row of the Jacobi eigenvectors are
##    rounding noise at large `n` (`R/quadrature.R` header).

## ── Stan source introspection ─────────────────────────────────────────
##
## The mode -> Stan-variable map is a property of the Stan file
## (`log_lik_g_qu` / `log_lik_g_la` / `log_lik_g`). The code parses it
## from the source and does not read the `$metadata()` of a fit object,
## so [integration_resolve()] can be tested on a local machine without
## CmdStan.

## Declaration of a Stan variable: an optional `array[...]` prefix, a
## base type, optional constraints, optional dimensions, then the name.
## A function signature (`vector f(int n) {`) is excluded, because the
## name is followed by `(` and not by `;` or `=`.
#' @noRd
.LB_STAN_DECL_RE <- paste0(
  "^\\s*(?:array\\s*\\[[^]]*\\]\\s*)?",
  "(?:int|real|complex|vector|row_vector|matrix|simplex|ordered|",
  "positive_ordered|unit_vector|cholesky_factor_corr|cholesky_factor_cov|",
  "corr_matrix|cov_matrix)",
  "\\s*(?:<[^>]*>)?\\s*(?:\\[[^]]*\\])?\\s+",
  "([A-Za-z_][A-Za-z0-9_]*)\\s*(?:[;=]|$)")

## Source lines with `//` comments removed. A `/* */` block comment
## stays: the programs of the package use `//`, and a declaration
## inside a block comment would read as a declaration. The callers of
## this function (`stan_data_vars()`, `stan_log_lik_vars()`,
## `.lb_stan_has_cholesky_corr()`) then see one name too many, which
## fills a standata field or raises the CSV precision.
#' @noRd
.lb_stan_lines <- function(path) {
  if (!file.exists(path))
    stop(sprintf("Stan source not found: %s", path))
  sub("//.*$", "", readLines(path, warn = FALSE))
}

## The line that closes the block which opens on line `start`, by brace
## counting from that line. `NA_integer_` when the count never returns
## to zero, i.e. when the block is not closed.
##
## The count is the one brace rule of the package: `{` and `}` of the
## lines as given. The caller removes `//` comments first; a brace in a
## string literal or in a `/* */` block comment counts.
##
## `after_start = TRUE` requires a closing line below `start`, which is
## what a caller that inserts lines inside the block needs; the default
## accepts a block that opens and closes on one line.
#' @noRd
.lb_dup_stan_block_end <- function(lines, start, after_start = FALSE) {
  depth <- 0L
  for (i in seq(start, length(lines))) {
    l <- lines[i]
    depth <- depth + nchar(gsub("[^{]", "", l)) - nchar(gsub("[^}]", "", l))
    if (depth <= 0L && (!after_start || i > start)) return(i)
  }
  NA_integer_
}

## The lines of one top-level block, by brace counting. `transformed
## data` does not match `^\\s*data\\s*\\{`, so the anchor is enough.
## A block that opens and closes on one line ends on that line.
#' @noRd
.lb_stan_block <- function(lines, block) {
  start <- grep(sprintf("^\\s*%s\\s*\\{", block), lines)
  if (length(start) == 0L) return(character(0))
  start <- start[1L]
  end <- .lb_dup_stan_block_end(lines, start)
  if (is.na(end)) end <- length(lines)
  lines[start:end]
}

## Names declared in `lines`.
#' @noRd
.lb_stan_decls <- function(lines) {
  m <- regmatches(lines, regexec(.LB_STAN_DECL_RE, lines))
  unique(vapply(m, function(x) if (length(x) == 2L) x[2L] else NA_character_,
                character(1)))
}

#' Names the `data` block of a Stan file declares
#'
#' Used to fill only the control variables that an integrate-loo program
#' declares. CmdStan ignores undeclared data, so the union would give
#' the same fit; the declared subset can be checked without a compiler.
#'
#' @param path Path of a `.stan` file.
#' @return Character vector of data variable names.
#' @export
#' @examples
#' "n_gh" %in% stan_data_vars(lb_path("stan", "pupil_sigma_group_marginal_w.stan"))
stan_data_vars <- function(path) {
  v <- .lb_stan_decls(.lb_stan_block(.lb_stan_lines(path), "data"))
  v[!is.na(v)]
}

#' `log_lik*` variables a Stan file declares
#'
#' The source of a program defines the integration variants that it
#' emits, so no fit is necessary to find them.
#'
#' @param path Path of a `.stan` file.
#' @return Character vector, e.g. `c("log_lik", "log_lik_g")`.
#' @export
#' @examples
#' stan_log_lik_vars(lb_path("stan", "gcse_bb_brms_integrate_loo.stan"))
stan_log_lik_vars <- function(path) {
  v <- .lb_stan_decls(.lb_stan_lines(path))
  v <- v[!is.na(v) & startsWith(v, "log_lik")]
  unname(v)
}

## ── Integration modes ─────────────────────────────────────────────────

## The mode of a cell whose integrate-loo program emits one unsuffixed
## `log_lik_g`. The registry declares it (`spec$integration`). For a LOO
## cell without a declared mode, the function takes the label from the
## LOGO cell of the same data
## (`sleep` -> `sleep_group` = "an", `sleep_t` -> `sleep_t_group` = "qu",
## `nabiximols` -> `nabiximols_group` = "qu"). This is the inverse of
## [basename_for_cell()]'s `_group` strip.
#' @noRd
.lb_declared_mode <- function(spec) {
  spec <- resolve_model(spec)
  if (length(spec$integration) == 1L) return(spec$integration)
  if (length(spec$integration) > 1L) return("an")
  twin <- .lb_find_cell(sprintf("%s_group", spec$id))
  if (!is.null(twin) && length(twin$integration) == 1L) return(twin$integration)
  "an"
}

## Map from integration mode to Stan variable. The single unsuffixed
## variant is keyed by the cell's declared mode, and the result is a
## named list keyed by mode, not by position.
#' @noRd
.lb_llg_spec <- function(vars, single_mode = "an") {
  spec <- list()
  if ("log_lik_g_qu" %in% vars) spec[["qu"]] <- "log_lik_g_qu"
  if ("log_lik_g_la" %in% vars) spec[["la"]] <- "log_lik_g_la"
  if ("log_lik_g" %in% vars) {
    if (length(spec) == 0L) spec[[single_mode]] <- "log_lik_g"
    else spec[["an"]] <- "log_lik_g"
  }
  spec
}

#' Integration modes a cell supports
#'
#' The modes the cell's Stan program for `role` can produce, derived from
#' the variables it declares. For every LOGO cell in the registry this
#' equals `spec$integration`; the check is a test
#' (`tests/testthat/test-est-integrated.R`).
#'
#' @param spec Cell id or registry entry.
#' @param role `"int"` or `"marg"`.
#' @return Character vector of modes, a subset of `an`, `qu`, `la`.
#' @export
#' @examples
#' integration_modes("gcse_bb_group")
#' integration_modes("sleep_t")
integration_modes <- function(spec, role = "int") {
  spec <- resolve_model(spec)
  path <- .lb_integration_stan(spec, role)
  ## The marginal program of a LOO cell (roaches) emits one
  ## per-observation `log_lik` of the declared mode.
  if (identical(role, "marg") && identical(spec$fold_kind, "loo"))
    return(.lb_declared_mode(spec))
  vars <- stan_log_lik_vars(path)
  modes <- names(.lb_llg_spec(vars, .lb_declared_mode(spec)))
  if (length(modes) == 0L && "log_lik" %in% vars)
    return(.lb_declared_mode(spec))
  modes
}

## Path of the Stan program of one role, or an error that names the
## cell, the role and the roles the cell has.
#' @noRd
.lb_integration_stan <- function(spec, role) {
  spec <- resolve_model(spec)
  rel <- spec$programs[[role]]
  if (is.null(rel) || !nzchar(rel))
    stop(sprintf(paste0("cell %s declares no programs$%s; it has %s. ",
                        "An integrated method is not available on this cell."),
                 spec$id, role,
                 if (length(spec$programs))
                   paste(names(spec$programs), collapse = ", ") else "none"))
  path <- .lb_cell_path(spec, rel)
  if (!file.exists(path))
    stop(sprintf("cell %s: Stan source %s not found (looked at %s)",
                 spec$id, rel, path))
  path
}

## ── Standata controls ─────────────────────────────────────────────────

#' Default quadrature and solver controls of the integrate-loo programs
#'
#' The generic defaults. Do not derive these numbers again: `1e-6` is the
#' LOGO `int` 1-D value, `1e-4` the nested inner value,
#' `tolerance`/`solver` the verbagg embedded-Laplace tuning, `n_gh = 64`
#' the pupil_sigma node count of the stored results. `int_group = 0`
#' computes every group; the GQ pass of a fold refit sets the held-out
#' group in a program that declares `int_group` ([integrated_log_lik()]).
#'
#' @format A named list.
#' @export
LB_INTEGRATE_CONTROLS <- list(
  integrate_1d_reltol       = 1e-6,
  inner_integrate_1d_reltol = 1e-4,
  integrate_1d_max_depth    = 15L,
  tolerance                 = 1e-6,
  solver                    = 1L,
  n_gh                      = 64L,
  int_group                 = 0L)

#' Per-cell control overrides
#'
#' Keyed by [basename_for_cell()], so `sleep_t` and `sleep_t_group` share one
#' entry. `sleep_t`'s integrand is nested adaptive quadrature. With the
#' generic `1e-6` outer tolerance, the bisection is so deep that a fold
#' does not finish in 20 minutes (measured). The tuned pair takes
#' seconds and keeps the per-fold integration error at 0.014 nat against
#' a 1e-5/1e-6 reference. `roaches` uses `1e-4`, the value of its
#' `psis_marg` program, which has the same integrand: at `1e-6`,
#' `integrate_1d` reaches its iteration limit in some reps.
#'
#' @format A named list of named lists.
#' @export
LB_INTEGRATE_CONTROL_OVERRIDE <- list(
  sleep_t = list(integrate_1d_reltol       = 1e-4,
                 inner_integrate_1d_reltol = 1e-5,
                 integrate_1d_max_depth    = 15L),
  roaches = list(integrate_1d_reltol       = 1e-4))

## Node count of the Gauss-Hermite rule in a cell's standata.
#' @noRd
.lb_gh_nodes <- function(spec, role = "int") {
  opts <- spec$adapter_opts %||% list()
  n <- if (identical(role, "marg")) opts$marg_gh_nodes %||% opts$gh_nodes
       else opts$gh_nodes %||% opts$marg_gh_nodes
  as.integer(n %||% LB_INTEGRATE_CONTROLS$n_gh)
}

#' Control variables for one integrated Stan program
#'
#' [LB_INTEGRATE_CONTROLS] with the cell's
#' [LB_INTEGRATE_CONTROL_OVERRIDE] applied, restricted to the variables
#' the program's `data` block declares, and with the Gauss-Hermite rule
#' expanded into `n_gh` / `gh_x` / `gh_w` when the program takes its
#' nodes from the data.
#'
#' The nodes are [gauss_hermite_cached()] in the physicists' convention
#' (`int f(x) exp(-x^2) dx`, weights summing to `sqrt(pi)`), as
#' `pupil_sigma_brms_integrate_loo.stan` documents. The weights are
#' closed-form; see the file header, design choice 2.
#'
#' @param spec Cell id or registry entry.
#' @param stan_file Path of the integrated Stan program.
#' @param role `"int"` or `"marg"`; selects which
#'   `adapter_opts` node count applies.
#' @return Named list of control values, possibly empty.
#' @export
#' @examples
#' names(integration_controls("nabiximols",
#'   lb_path("stan", "nabiximols_brms_integrate_loo.stan")))
integration_controls <- function(spec, stan_file, role = "int") {
  spec <- resolve_model(spec)
  ctl <- utils::modifyList(
    LB_INTEGRATE_CONTROLS,
    LB_INTEGRATE_CONTROL_OVERRIDE[[basename_for_cell(spec)]] %||% list())
  declared <- stan_data_vars(stan_file)
  out <- ctl[intersect(names(ctl), declared)]
  if ("gh_x" %in% declared || "gh_w" %in% declared) {
    n <- .lb_gh_nodes(spec, role)
    gh <- gauss_hermite_cached(n, probabilists = FALSE)
    out$n_gh <- as.integer(n)
    out$gh_x <- as.numeric(gh$nodes)
    out$gh_w <- as.numeric(gh$weights)
  }
  out
}

## Fill absent control fields only, so an explicit caller override takes
## precedence.
#' @noRd
.lb_apply_controls <- function(sd, ctl) {
  for (k in names(ctl)) if (is.null(sd[[k]])) sd[[k]] <- ctl[[k]]
  sd
}

## ── Resolution ────────────────────────────────────────────────────────

#' Resolve the integrated Stan program, mode and variable of one cell
#'
#' This function decides the file, the integration mode, the Stan
#' variable and the quadrature nodes. It reads only the registry and the
#' Stan source, so it runs without CmdStan.
#'
#' The mode applies to LOGO: it selects between the `log_lik_g_qu` and
#' `log_lik_g_la` columns of a dual-variant program. A LOO fold always
#' reads the per-observation `log_lik`, and its `mode` is a label (the
#' integrator the cell's program uses, from the LOGO cell) that names the
#' memo key.
#'
#' @param spec Cell id or registry entry.
#' @param mode `"an"`, `"qu"`, `"la"`, or `NULL` for the cell's only
#'   mode.
#' @param role `"int"` (integrated log-likelihood GQ) or `"marg"` (a
#'   fitted marginal model: per observation on a LOO cell such as roaches,
#'   per group on a LOGO cell such as the pupil
#'   pure-marginal model).
#' @return A list with `cell`, `role`, `mode`, `modes`, `stan` (absolute
#'   path), `stan_rel`, `variable`, `per` (`"obs"` or `"group"`),
#'   `gh_nodes`, `gh_in_data` and `controls`.
#' @export
#' @examples
#' r <- integration_resolve("sleep_t")
#' basename(r$stan)
#' r$gh_nodes
#' integration_resolve("gcse_bb_group", "la")$variable
integration_resolve <- function(spec, mode = NULL,
                                role = c("int", "marg")) {
  role <- match.arg(role)
  spec <- resolve_model(spec)
  path <- .lb_integration_stan(spec, role)
  modes <- integration_modes(spec, role)
  if (is.null(mode)) {
    if (length(modes) != 1L)
      stop(sprintf(paste0("integration_resolve(%s, role = %s): the cell has ",
                          "%d integration modes (%s); pass one explicitly ",
                          "through the method's config$mode"),
                   spec$id, role, length(modes),
                   paste(modes, collapse = ", ")))
    mode <- modes[1L]
  }
  if (!mode %in% modes)
    stop(sprintf(paste0("integration_resolve(%s, role = %s): mode \"%s\" is ",
                        "not available; %s emits %s"),
                 spec$id, role, mode, basename(path),
                 paste(modes, collapse = ", ")))
  if (length(spec$integration) && !mode %in% spec$integration &&
        identical(spec$fold_kind, "logo"))
    stop(sprintf(paste0("integration_resolve(%s): mode \"%s\" is not in the ",
                        "registry's integration = %s"),
                 spec$id, mode, paste(spec$integration, collapse = ", ")))
  vars <- stan_log_lik_vars(path)
  per <- if (identical(spec$fold_kind, "loo")) "obs" else "group"
  variable <- if (identical(per, "obs")) "log_lik"
              else .lb_llg_spec(vars, .lb_declared_mode(spec))[[mode]]
  if (identical(role, "marg") && identical(spec$fold_kind, "logo")) {
    variable <- "log_lik_g"
    per <- "group"
  }
  if (is.null(variable) || !variable %in% vars)
    stop(sprintf(paste0("integration_resolve(%s, role = %s, mode = %s): %s ",
                        "declares %s, not the expected %s"),
                 spec$id, role, mode, basename(path),
                 paste(vars, collapse = ", "), variable %||% "<none>"))
  ctl <- integration_controls(spec, path, role)
  list(cell = spec$id, role = role, mode = mode, modes = modes,
       stan = path, stan_rel = spec$programs[[role]], variable = variable,
       per = per, gh_nodes = .lb_gh_nodes(spec, role),
       gh_in_data = "gh_x" %in% stan_data_vars(path), controls = ctl)
}

## ── The integrated log-likelihood (generated quantities) ──────────────

## Stan data for a GQ pass: the cell's full-data standata, without the
## mixture flags (the integrate-loo programs declare no `mixis`, and a
## mixture-tilted data set would change the integrand without a
## warning), plus the controls.
#' @noRd
.lb_integrated_standata <- function(ad, spec, data, res) {
  sd <- ad$standata(spec, data, train_idx = NULL)
  sd$mixis <- NULL
  sd$mixis_alpha <- NULL
  .lb_apply_controls(sd, res$controls)
}

## The group that a GQ pass for one fold needs: the held-out group of a
## LOGO fold, the group of the held-out observation of a LOO fold. Set
## only in a program that declares `int_group`; there the other columns
## of the matrix are NaN.
#' @noRd
.lb_int_select_group <- function(sd, res, fold) {
  if (is.null(fold) || !("int_group" %in% stan_data_vars(res$stan))) return(sd)
  f <- as.integer(fold)
  sd$int_group <- as.integer(if (identical(res$per, "obs")) sd$J_1[f] else f)
  sd
}

## Run the integrate-loo program's generated quantities on a bundle's
## draws and return the S x n_folds matrix. `fold` (a fold refit) limits
## the pass to the group of that fold where the program allows it
## ([.lb_int_select_group()]); only column `fold` is then finite.
#' @noRd
.lb_integrated_gq <- function(ad, spec, bundle, res, seed = NULL,
                              fold = NULL) {
  if (is.null(bundle$fit))
    stop(sprintf(paste0("integrated_log_lik(%s): the full-fit bundle has no ",
                        "CmdStanMCMC (fit is NULL). The integrated methods ",
                        "run %s as standalone generated quantities on the ",
                        "fit's draws, which needs the live fit object; a ",
                        "stripped fixture cannot carry it."),
                 spec$id, basename(res$stan)))
  data <- ad$load_data(spec)
  sd <- .lb_int_select_group(.lb_integrated_standata(ad, spec, data, res),
                             res, fold)
  model <- compile_model(res$stan)
  seed <- as.integer(seed %||% seed_for(spec, bundle$meta$rep_id %||% 1L,
                                        "full"))
  lb_log("integrated GQ %s: %s -> %s", spec$id, basename(res$stan),
         res$variable)
  ## `generate_quantities()` does not accept `$sample()`'s
  ## `show_messages` / `show_exceptions`: they give the error "unused
  ## arguments", and a caller that catches it fills the whole cell with NA.
  ##
  ## `sig_figs` is the precision of the output CSV of the pass, so the
  ## integrated log-likelihood keeps the precision of the cell. The
  ## input precision is that of the fit: cmdstanr passes the CSV files
  ## of `bundle$fit` to the pass as they are.
  gq <- model$generate_quantities(fitted_params = bundle$fit, data = sd,
                                  seed = seed, parallel_chains = 1L,
                                  sig_figs = .lb_gq_sig_figs(spec))
  m <- unclass(posterior::as_draws_matrix(gq$draws(res$variable,
                                                   format = "matrix")))
  dimnames(m) <- list(NULL, colnames(m))
  ## Width check: these programs emit both `log_lik` (N) and
  ## `log_lik_g` (N_1), and the LOO and LOGO cells share one file. The
  ## wrong vector would index the wrong fold without an error.
  nf <- n_folds(spec, data)
  if (ncol(m) != nf)
    stop(sprintf(paste0("integrated_log_lik(%s): %s has %d columns, the cell ",
                        "has %d folds"),
                 spec$id, res$variable, ncol(m), nf))
  m
}

#' Integrated log-likelihood of one fold
#'
#' The `integrated_log_lik(bundle, fold, mode)` member of the adapter
#' interface ([adapter_base()]), as a free function. It
#' compiles the cell's integrated Stan program, runs its generated
#' quantities on the full fit's draws once per `(bundle, mode)` through
#' the memo, and returns the fold's length-`S` vector.
#'
#' The memo key is `integrated_log_lik_<mode>`, so `psis_int_qu` and
#' `psis_int_la` on a dual-variant cell run one GQ pass each. The folds
#' of a rep after the first fold run no GQ pass.
#'
#' An estimator in a methods file ([read_methods()]) calls this function
#' for the integrated vector of the fold. Its entry declares
#' `needs = "integrated_log_lik"` and `requires_program = "int"`, and
#' holds the integration mode in `config$mode`, as the built-in
#' `psis_int_<mode>` entries do. [resolve_methods()] then runs the
#' method only on a cell that ships the integrate-loo program and emits
#' that mode. A cell with one mode also takes `mode = NULL`.
#'
#' @param ad Adapter, see [adapter_for()].
#' @param spec Cell id or registry entry.
#' @param bundle The full-fit bundle; `$fit` must still be available.
#' @param fold Fold id.
#' @param mode Integration mode, or `NULL` for the cell's only mode.
#' @param memo A [memo_new()] environment, or `NULL` to disable caching.
#' @param role `"int"` or `"marg"`.
#' @param seed Optional GQ seed. The integrate-loo generated-quantities
#'   blocks draw no random numbers, so it only has to exist.
#' @return Numeric vector of length `S`.
#' @export
#' @examples
#' \dontrun{
#' ## Inside the `estimate` function of a method entry with
#' ## `needs = "integrated_log_lik"`, `requires_program = "int"` and
#' ## `config = list(mode = "an")`.
#' ll <- integrated_log_lik(ad, spec, full, fold, mode = config$mode,
#'                          memo = memo)
#' psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))
#' }
integrated_log_lik <- function(ad, spec, bundle, fold, mode = NULL,
                               memo = NULL, role = "int", seed = NULL) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, mode, role)
  key <- sprintf("integrated_log_lik_%s", res$mode)
  m <- memo_get(memo, key,
                function() .lb_integrated_gq(ad, spec, bundle, res, seed))
  fold <- as.integer(fold)
  if (is.na(fold) || fold < 1L || fold > ncol(m))
    stop(sprintf("integrated_log_lik(%s): fold %s outside 1:%d", spec$id,
                 format(fold), ncol(m)))
  as.numeric(m[, fold])
}

#' Integrated log-likelihood of one fold at unconstrained parameter rows
#'
#' The integrated counterpart of [stan_log_lik_upars()], for moment
#' matching on the integrated fold log-likelihood (`psis_mm_int_<mode>`).
#' The returned function constrains the rows with the full
#' fit (`fit$constrain_variables()`), keeps the variables of the
#' integrate-loo program's `parameters` block, and runs that program's
#' generated quantities on them with the data of [integrated_log_lik()].
#' It returns column `fold` of the same Stan variable, so at the original
#' draws it gives the value of [integrated_log_lik()].
#'
#' The `parameters` block of every integrate-loo program is identical to
#' the cell's own program (see the file header), so the constrained rows
#' of the full fit are valid input.
#'
#' Rows where `mask` is `FALSE` are not sent to the generated quantities
#' and get the value 0. Moment matching passes the rows where the log
#' density is `-Inf`: these rows have zero weight, so any finite value
#' gives the same estimate, and the generated quantities can throw on
#' them.
#'
#' Cost: one CmdStan `generate_quantities` run per call, against the rows
#' in `mask`. The program computes the log-likelihood of every fold in each
#' call.
#'
#' @param ad Adapter, see [adapter_for()].
#' @param spec Cell id or registry entry.
#' @param bundle The full-fit bundle; `$fit` must still be available.
#' @param fold Fold id.
#' @param mode Integration mode, or `NULL` for the cell's only mode.
#' @param role `"int"` or `"marg"`.
#' @return A function `(upars, mask = NULL)` that returns a numeric
#'   vector of length `nrow(upars)`.
#' @export
integrated_log_lik_upars <- function(ad, spec, bundle, fold, mode = NULL,
                                     role = "int") {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, mode, role)
  if (is.null(bundle$fit))
    stop(sprintf(paste0("integrated_log_lik_upars(%s): the full-fit bundle ",
                        "has no CmdStanMCMC (fit is NULL), so ",
                        "constrain_variables() cannot map the unconstrained ",
                        "rows back."), spec$id))
  data <- ad$load_data(spec)
  nf <- n_folds(spec, data)
  fold <- as.integer(fold)
  if (is.na(fold) || fold < 1L || fold > nf)
    stop(sprintf("integrated_log_lik_upars(%s): fold %s outside 1:%d",
                 spec$id, format(fold), nf))
  sd <- .lb_integrated_standata(ad, spec, data, res)
  model <- compile_model(res$stan)
  pars <- .lb_stan_par_names(model)
  if (!length(pars))
    stop(sprintf(paste0("integrated_log_lik_upars(%s): cannot read the ",
                        "parameters block names of %s"),
                 spec$id, basename(res$stan)))
  fit <- bundle$fit
  seed <- as.integer(seed_for(spec, bundle$meta$rep_id %||% 1L, "full"))
  function(upars, mask = NULL) {
    upars <- as.matrix(upars)
    n <- nrow(upars)
    keep_rows <- if (is.null(mask)) rep(TRUE, n) else as.logical(mask)
    if (length(keep_rows) != n)
      stop(sprintf(paste0("integrated_log_lik_upars(%s): mask has length %d, ",
                          "upars has %d rows"), spec$id, length(keep_rows), n))
    keep_rows[is.na(keep_rows)] <- FALSE
    out <- numeric(n)
    if (!any(keep_rows)) return(out)
    con <- .lb_constrain_draws(fit, upars[keep_rows, , drop = FALSE])
    ## The draws go in as a draws object, which cmdstanr writes to a
    ## CSV with the round-trip precision of `data.table::fwrite()` (15
    ## digits), above the constraint tolerance of Stan. `sig_figs` sets
    ## the precision of the output CSV of the pass.
    gq <- model$generate_quantities(
      fitted_params = .lb_gq_fitted_params(fit, con, pars),
      data = sd, seed = seed, parallel_chains = 1L,
      sig_figs = .lb_gq_sig_figs(spec))
    m <- unclass(posterior::as_draws_matrix(gq$draws(res$variable,
                                                     format = "matrix")))
    ## The same width check as `.lb_integrated_gq()`.
    if (ncol(m) != nf)
      stop(sprintf(paste0("integrated_log_lik_upars(%s): %s has %d columns, ",
                          "the cell has %d folds"),
                   spec$id, res$variable, ncol(m), nf))
    out[keep_rows] <- as.numeric(m[, fold])
    out
  }
}

## ── Per-process fit cache for the rep-level fits ──────────────────────
##
## The contract: three fit sites are rep-level. One MCMC run is used for
## every fold of the rep.
##
##   fit_marginal(fold = NULL)   slot `marginal_full:<cell>`
##   fit_intpsis()               slot `intpsis:<cell>`
##   ad$fit_mixture()            slots `mix:<cell>` and `mix_bal:<cell>`
##                               (`.lb_mixis_fit()`, `R/est_mixis.R`)
##
## Each of them runs once per rep. The memo is per fold (`R/memo.R`),
## so it cannot hold them: a per-fold memo would refit each of them on
## every fold. This cache uses the same method as `compile_model()`'s
## model cache: the package namespace, not `.GlobalEnv` (a mirai daemon
## clears the global environment between tasks).
##
## One slot per `(cell, role)`, keyed by `(rep_id, sampling)`. A new rep
## therefore evicts the previous rep's fit on first use, and the daemon
## holds at most one `CmdStanMCMC` per role in memory.
##
## The worker must call [clear_rep_fit_cache()] when it moves to the next
## rep. Without the call, up to four unused `CmdStanMCMC` objects stay in
## memory; [clear_rep_fit_cache()] gives the details.
.lb_rep_fit_cache <- new.env(parent = emptyenv())

#' @noRd
.lb_rep_fit <- function(slot, key, compute) {
  hit <- get0(slot, envir = .lb_rep_fit_cache, inherits = FALSE)
  if (!is.null(hit) && identical(hit$key, key)) return(hit$value)
  value <- compute()
  assign(slot, list(key = key, value = value), envir = .lb_rep_fit_cache)
  value
}

#' Drop the cached rep-level fits
#'
#' Frees the rep-level fits this process holds: the pure-marginal full
#' fit ([fit_marginal()]), the integrated-PSIS fit ([fit_intpsis()]) and
#' the two mixture-proposal fits (`ad$fit_mixture()`, through
#' `.lb_mixis_fit()`).
#'
#' The worker must call this function when it moves to the next rep.
#' The results are correct without the call: each slot is keyed by
#' `(rep_id, sampling)`, so a stale fit is evicted on first use. But
#' that eviction is lazy. The fits of a finished rep stay in memory until
#' the next rep asks for the same role. After a rep that fails part way,
#' they stay in memory until the daemon stops. Four `CmdStanMCMC` objects
#' in memory are 250 MB at S = 16000 on the lsat cell.
#'
#' @return `invisible(NULL)`.
#' @export
#' @examples
#' clear_rep_fit_cache()
clear_rep_fit_cache <- function() {
  rm(list = ls(.lb_rep_fit_cache, all.names = TRUE),
     envir = .lb_rep_fit_cache)
  invisible(NULL)
}

## ── The pure-marginal fits (mlbridge_marg / cvbridge_marg) ─────────────────

#' Stan data for a pure-marginal fit
#'
#' The cell's full standata plus the per-group weight vector
#' `subj_w`, with `subj_w[fold] = 0` for a leave-one-group-out fit. The
#' marginal programs do not drop rows: `N`, `X`, `Y` and `J_1` are
#' identical between the full fit and every fold refit, so the two
#' parameter spaces match and the bridge is well posed.
#'
#' @param ad Adapter.
#' @param spec Cell id or registry entry.
#' @param data Cell data from `ad$load_data()`.
#' @param res Resolution from [integration_resolve()] with
#'   `role = "marg"`.
#' @param fold Fold id to leave out, or `NULL` for the full fit.
#' @return A Stan data list.
#' @export
marginal_standata <- function(ad, spec, data, res, fold = NULL) {
  spec <- resolve_model(spec)
  sd <- ad$standata(spec, data, train_idx = NULL)
  n_1 <- as.integer(sd$N_1 %||% NA_integer_)
  if (is.na(n_1))
    stop(sprintf(paste0("marginal_standata(%s): the standata has no N_1; the ",
                        "pure-marginal model needs the group count"), spec$id))
  sd$weights <- rep(1, as.integer(sd$N))
  subj_w <- rep(1, n_1)
  if (!is.null(fold)) {
    fold <- as.integer(fold)
    if (is.na(fold) || fold < 1L || fold > n_1)
      stop(sprintf("marginal_standata(%s): fold %s outside 1:%d", spec$id,
                   format(fold), n_1))
    subj_w[fold] <- 0
  }
  sd$subj_w <- subj_w
  .lb_apply_controls(sd, res$controls)
}

#' Fit the pure-marginal model of a pupil cell
#'
#' Fits `spec$programs$marg` (`<cell>_marginal_w.stan`), in which the
#' per-subject latents are integrated out inside the likelihood, so the
#' target itself is the integrated per-subject marginal. `fold = NULL`
#' gives the full fit; a fold id gives the leave-that-group-out fit
#' through `subj_w[fold] = 0`. `mlbridge_marg` and `cvbridge_marg` need
#' both.
#'
#' The full fit is cached per process and per `(cell, rep, S)`, because
#' every fold of the rep bridges against the same one.
#'
#' @param ad Adapter, see [adapter_for()].
#' @param spec Cell id or registry entry.
#' @param rep_id Rep index.
#' @param sampling Sampler settings, see [sampling_for()].
#' @param data Cell data; loaded from the adapter when `NULL`.
#' @param fold Fold id to leave out, or `NULL`.
#' @param seed Optional MCMC seed, overriding [seed_for()]. The bridge
#'   estimators retry a fit whose draws hit the RE-correlation boundary
#'   (`|cor| -> 1` unconstrains to `+-Inf`, and no bridge can use the
#'   fit), and a retry needs a different stream.
#'   A seeded call is not cached, because the cache key is the rep.
#' @return A [fit_bundle()] whose `$log_lik_g` is the `S x N_1` matrix of
#'   integrated per-group log-likelihoods and whose `$log_lik` is `NULL`.
#' @export
fit_marginal <- function(ad, spec, rep_id, sampling, data = NULL,
                         fold = NULL, seed = NULL) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, NULL, "marg")
  target <- if (is.null(fold)) "full" else as.integer(fold)
  run <- function() {
    d <- data %||% ad$load_data(spec)
    sd <- marginal_standata(ad, spec, d, res, fold)
    model <- compile_model(res$stan)
    b <- fit_one_target(model, sd, sampling,
                        as.integer(seed %||% seed_for(spec, rep_id, target)),
                        label = sprintf("%s rep%03d marginal %s", spec$id,
                                        as.integer(rep_id),
                                        if (is.null(fold)) "full"
                                        else sprintf("fold%04d", fold)))
    ## The bridge samplers need `$log_prob()` / `$unconstrain_draws()`.
    ## The fit initializes them here.
    ## cmdstanr < 1.0: `compile_model()` compiled them with the model;
    ## cmdstanr >= 1.0: this call compiles them (once per program and process).
    try(b$fit$init_model_methods(), silent = TRUE)
    b$meta <- list(cell = spec$id, rep_id = as.integer(rep_id),
                   target = target, S = posterior::ndraws(b$draws),
                   seed = b$meta$seed)
    ## `log_lik` stays NULL: the marginal program has no per-observation
    ## log-likelihood, and the brms adapter's R reconstruction would build
    ## the conditional one without a warning. The integrated per-group
    ## matrix is a separate element.
    b["log_lik"] <- list(NULL)
    b$log_lik_g <- unclass(posterior::as_draws_matrix(
      b$fit$draws(res$variable, format = "matrix")))
    b$resolution <- res
    b
  }
  if (!is.null(fold) || !is.null(seed)) return(run())
  .lb_rep_fit(sprintf("marginal_full:%s", spec$id),
              sprintf("%d|%s", as.integer(rep_id),
                      paste(unlist(sampling), collapse = ",")),
              run)
}

## ── The integrated-PSIS fit (roaches) ─────────────────────────────────

#' Stan data for the integrated-PSIS program
#'
#' The rstanarm roaches data with `sqrt(roach1)`, the `log(exposure2)`
#' offset, and the quadrature tolerance. The data frame is the snapshot
#' `inst/extdata/roaches_intpsis.rds` (the package uses CmdStanR only and
#' does not call `data(roaches)`).
#'
#' `reltol` is `1e-4` instead of the generic `1e-6` of [LB_INTEGRATE_CONTROLS]:
#' `1e-6` makes 4 % to 10 % of reps fail with "NAs not allowed in input"
#' when `integrate_1d` hits its iteration cap, and `1e-3` inflates the
#' PSIS Pareto-k on about 30 % of reps (measured).
#'
#' @param df The cell data frame.
#' @param reltol `integrate_1d` relative tolerance.
#' @return A Stan data list with `N`, `P`, `X`, `y`, `offsett` and
#'   `integrate_1d_reltol`.
#' @export
#' @examples
#' intpsis_standata(readRDS(lb_path("extdata", "roaches_intpsis.rds")))$P
intpsis_standata <- function(df, reltol = 1e-4) {
  need <- c("y", "treatment", "senior", "exposure2", "sqrt_roach1")
  missing <- setdiff(need, names(df))
  if (length(missing))
    stop(sprintf("intpsis_standata: the data frame is missing %s",
                 paste(missing, collapse = ", ")))
  x <- as.matrix(df[, c("sqrt_roach1", "treatment", "senior"), drop = FALSE])
  dimnames(x) <- list(NULL, colnames(x))
  list(N = nrow(df), P = ncol(x), offsett = as.numeric(log(df$exposure2)),
       X = x, y = as.integer(df$y),
       integrate_1d_reltol = as.numeric(reltol))
}

#' Fit the integrated-PSIS program of the roaches cell
#'
#' `poisson_vi_integrate.stan` marginalizes the observation-level latent
#' `z[i]` with `integrate_1d` and emits the integrated per-observation
#' `log_lik`. It is a separate program on a separate data source
#' (`adapter_opts$marg_data`). Its parameter block differs from the brms
#' one, so a generated-quantities pass on the draws of the cell's own fit
#' is not possible.
#'
#' The fit is cached per process and per `(cell, rep, S)`: one fit is
#' used for all 262 folds of the rep.
#'
#' @param ad Adapter (unused; present so every fit site has one
#'   signature).
#' @param spec Cell id or registry entry.
#' @param rep_id Rep index.
#' @param sampling Sampler settings, see [sampling_for()].
#' @param reltol `integrate_1d` relative tolerance, from the method's
#'   `config$reltol`.
#' @return A [fit_bundle()] whose `$log_lik` is the `S x N` integrated
#'   log-likelihood matrix.
#' @export
fit_intpsis <- function(ad, spec, rep_id, sampling, reltol = 1e-4) {
  spec <- resolve_model(spec)
  res <- integration_resolve(spec, NULL, "marg")
  rel <- (spec$adapter_opts %||% list())$marg_data
  if (is.null(rel))
    stop(sprintf(paste0("fit_intpsis(%s): the cell declares no ",
                        "adapter_opts$marg_data"), spec$id))
  run <- function() {
    path <- .lb_cell_path(spec, rel)
    if (!file.exists(path))
      stop(sprintf("fit_intpsis(%s): cell data file not found (looked at %s)",
                   spec$id, path))
    sd <- intpsis_standata(readRDS(path), reltol)
    model <- compile_model(res$stan)
    b <- fit_one_target(model, sd, sampling, seed_for(spec, rep_id, "full"),
                        label = sprintf("%s rep%03d intpsis", spec$id,
                                        as.integer(rep_id)))
    b$meta <- list(cell = spec$id, rep_id = as.integer(rep_id),
                   target = "intpsis", S = posterior::ndraws(b$draws),
                   seed = b$meta$seed)
    b["log_lik"] <- list(unclass(posterior::as_draws_matrix(
      b$fit$draws(res$variable, format = "matrix"))))
    b$resolution <- res
    b
  }
  .lb_rep_fit(sprintf("intpsis:%s", spec$id),
              sprintf("%d|%g|%s", as.integer(rep_id), reltol,
                      paste(unlist(sampling), collapse = ",")),
              run)
}
