## fixtures.R --- test fixtures: bundles made portable.
##
## A test fixture is a fit bundle produced by the package adapters and
## written to disk, so that tests can run the estimators without a new
## fit.
##
## A `CmdStanMCMC` and a `CmdStanModel` do not work after a transfer
## between hosts: both hold paths into the job's TMPDIR and a pointer to
## a compiled executable. So `strip_bundle()` evaluates everything that
## needs the fit object before it drops the fit:
##
##   `upars`          unconstrained draws of the first rows;
##   `log_dens`       joint log density (with Jacobian) at those rows;
##   `constrained_50` the constrained rows that `upars` comes from.
##
## An estimator that needs `$log_prob()` on arbitrary draws cannot run on
## a fixture. Thus an identity test of the bridge or moment-matching
## estimators needs a fit object.

## ── Strip ─────────────────────────────────────────────────────────────

## Generated-quantity variable names of the model behind a bundle, minus
## `log_lik`. Read them while the bundle holds the `CmdStanModel`: the
## thinning code below needs the names after the model is dropped.
#' @noRd
.lb_gq_vars <- function(bundle) {
  v <- tryCatch(bundle$model$variables(), error = function(e) NULL)
  if (is.null(v) || is.null(v$generated_quantities)) return(character(0))
  setdiff(names(v$generated_quantities), "log_lik")
}

#' Make a fit bundle portable
#'
#' Drops the `fit` and `model` objects of a [fit_bundle()] and adds the
#' three quantities that need them, evaluated before the drop: `upars`,
#' `log_dens` and `constrained_50`. The result is plain data: it
#' serializes, transfers between hosts and reloads.
#'
#' The returned object is still an `lb_bundle` and still passes
#' [validate_bundle()]: `fit` and `model` are present with a `NULL`
#' value, which is the documented draws-only form.
#'
#' @param bundle A fit bundle with a non-NULL `$fit`, from the adapter's
#'   `fit_full()` or `fit_fold()`.
#' @param ad The adapter the bundle came from, see [adapter_for()].
#'   `unconstrain()` and `log_density()` are called on it.
#' @param n_upars Number of leading draws to unconstrain and evaluate the
#'   log density at. Capped at the draw count.
#' @return An `lb_bundle` with `fit = NULL`, `model = NULL` and the extra
#'   elements `upars` (`n_upars x D`), `log_dens` (length `n_upars`),
#'   `constrained_50` (`n_upars x P`) and `gq_vars`.
#' @export
strip_bundle <- function(bundle, ad, n_upars = 50L) {
  if (!is_bundle(bundle))
    stop(sprintf("strip_bundle: not an lb_bundle, got %s",
                 paste(class(bundle), collapse = "/")))
  if (is.null(bundle$fit))
    stop("strip_bundle: the bundle has no fit object; upars and log_dens cannot be evaluated")
  n <- min(as.integer(n_upars), posterior::ndraws(bundle$draws))
  con <- bundle$draws[seq_len(n), , drop = FALSE]
  up <- ad$unconstrain(bundle, con)
  ld <- as.numeric(ad$log_density(bundle, up))
  out <- fit_bundle(fit = NULL, model = NULL, standata = bundle$standata,
                    draws = bundle$draws, log_lik = bundle$log_lik,
                    diag = bundle$diag, meta = bundle$meta)
  out$upars <- up
  out$log_dens <- ld
  out$constrained_50 <- con
  out$gq_vars <- .lb_gq_vars(bundle)
  out$thinned <- FALSE
  out
}

#' Drop the generated quantities of a stripped bundle
#'
#' The size control of [save_fixture()]: keeps the parameters, the
#' transformed parameters and `log_lik`, and removes every other
#' generated quantity from `draws` and `constrained_50`. `upars` and
#' `log_dens` are unaffected, because the unconstrained space contains no
#' generated quantity.
#'
#' @param bundle A bundle from [strip_bundle()].
#' @return The bundle, with `thinned = TRUE` when variables were removed.
#' @export
thin_fixture_draws <- function(bundle) {
  gq <- bundle$gq_vars
  if (length(gq) == 0L) return(bundle)
  keep <- setdiff(posterior::variables(bundle$draws, with_indices = FALSE), gq)
  if (length(keep) == 0L) return(bundle)
  bundle$draws <- posterior::subset_draws(bundle$draws, variable = keep)
  bundle$constrained_50 <- posterior::subset_draws(bundle$constrained_50,
                                                   variable = keep)
  bundle$thinned <- TRUE
  bundle
}

## ── Write and read ────────────────────────────────────────────────────

#' Write one test fixture
#'
#' Writes through [safe_saveRDS()] and enforces the size target
#' `max_mb` (`tests/fixtures/README.md` §"Size"). A file above `max_mb`
#' is rewritten with
#' [thin_fixture_draws()] applied to `$full` and to every entry of
#' `$folds`, and the thinning is logged and recorded in
#' `bundle_list$thinned`.
#'
#' @param bundle_list The fixture list: `cell`, `S`, `full` (a stripped
#'   bundle), `folds` (named list of stripped bundles), `fold_obs` and
#'   the provenance fields. See `tests/fixtures/README.md`.
#' @param path Destination `.rds` path. Its directory is created.
#' @param max_mb Size target in MB; above it, the generated quantities
#'   other than `log_lik` are dropped.
#' @return Invisibly, a list with `path`, `mb` and `thinned`.
#' @export
save_fixture <- function(bundle_list, path, max_mb = 20) {
  safe_saveRDS(bundle_list, path)
  mb <- as.numeric(file.size(path)) / 1024^2
  thinned <- FALSE
  if (is.finite(mb) && mb > max_mb) {
    bundle_list$full <- thin_fixture_draws(bundle_list$full)
    bundle_list$folds <- lapply(bundle_list$folds, thin_fixture_draws)
    bundle_list$thinned <- TRUE
    safe_saveRDS(bundle_list, path)
    new_mb <- as.numeric(file.size(path)) / 1024^2
    lb_log(paste0("%s: %.1f MB is above the %.0f MB target; dropped the generated ",
                  "quantities other than log_lik -> %.1f MB"),
           basename(path), mb, max_mb, new_mb)
    mb <- new_mb
    thinned <- TRUE
  }
  invisible(list(path = path, mb = mb, thinned = thinned))
}

#' Read one test fixture
#'
#' The counterpart of [save_fixture()], with the two checks an identity
#' test would otherwise repeat: the file exists, and the object has the
#' fixture fields. Tests skip a missing fixture with
#' `skip_if_not(file.exists(path))`; see `tests/fixtures/README.md`.
#'
#' @param path Path of a `.rds` written by [save_fixture()].
#' @return The fixture list.
#' @export
load_fixture <- function(path) {
  if (!file.exists(path))
    stop(sprintf("load_fixture: %s not found (run `make fixtures` then `make fetch-fixtures`)",
                 path))
  x <- readRDS(path)
  missing <- setdiff(c("cell", "S", "full", "folds", "fold_obs"), names(x))
  if (length(missing) > 0)
    stop(sprintf("load_fixture(%s): not a fixture, missing %s", path,
                 paste(missing, collapse = ", ")))
  x
}

#' Path of one test fixture
#'
#' `<dir>/<cell>_S<S>.rds`. One file per cell: the full-fit bundle, the
#' first few fold bundles and their held-out observation indices.
#'
#' @param cell Cell id.
#' @param S Total post-warmup draws of the capture (1000 for the shipped
#'   fixtures).
#' @param dir Fixture directory, `tests/fixtures` by default.
#' @return A file path.
#' @export
#' @examples
#' fixture_path("sleep", 1000)
fixture_path <- function(cell, S, dir = NULL) {
  ## `test_dir()` runs from tests/testthat, scripts from the package root.
  ## Use the first candidate that exists, so that the working directory
  ## does not make identity tests skip. With a wrong directory, every
  ## fixture test skips without an error.
  if (is.null(dir)) {
    cands <- c(file.path("tests", "fixtures"), file.path("..", "fixtures"),
               file.path(getOption("loobench.root", "."), "tests", "fixtures"))
    hit <- cands[dir.exists(cands)]
    dir <- if (length(hit)) hit[[1]] else cands[[1]]
  }
  file.path(dir, sprintf("%s_S%d.rds", cell, as.integer(S)))
}
