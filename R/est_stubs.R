## est_stubs.R --- index of the estimator modules, and the place for a
## placeholder estimator of a new METHOD_REGISTRY method.
##
## Each estimator replaces the placeholder of the same name. The
## contract is
##
##   est_<id>(ad, spec, full, fold, config, rep_id, sampling, memo)
##     -> named list of scalars, names == METHOD_REGISTRY[[id]]$columns
##
## `METHOD_REGISTRY` reaches these through `est_ref(<id>)`, which
## resolves `est_<id>` at call time, so a new module replaces its
## placeholder with no registry edit.

# ── PSIS, moment matching, bridge and brute force ─────────────────────
##
## `est_psis` is in `R/est_psis.R`.
## `est_psis_mm` is in `R/est_mm.R`.
## `est_cvbridge` / `est_cvbridge_mmall` / `est_brute` /
## `est_brute_mm` are in `R/est_bridge.R`.

# ── mixture IS ─────────────────────────────────────────────────────────
##
## `est_mixis` / `est_mixis_bal` are in `R/est_mixis.R`, with the
## mixture fit itself in `adapter_base()$fit_mixture()`
## ([mixture_target()], `R/adapter.R`).

# ── integrated ─────────────────────────────────────────────────────────
##
## `est_psis_int_an` / `_la` / `_qu`, `est_psis_marg`,
## `est_mlbridge_marg` and `est_cvbridge_marg` are in `R/est_integrated.R`;
## the Stan resolution and the three fit sites they need are in
## `R/adapter_integrated.R`.

# ── ISC ────────────────────────────────────────────────────────────────
##
## `est_psis_int_la_isc` is in `R/est_isc.R` (the Stan split-RQMC
## engine, default configuration in the registry), with the GQ standata
## in [isc_standata()] and the
## corrected per-draw marginal in [isc_log_lik()].
##
## `est_brute_int_la_isc`, `est_mixis_int_la_isc` and
## `est_mixis_bal_int_la_isc` are in `R/est_integrated_cv.R`: the same
## corrected marginal, on the fold refit and on the two mixture fits.

# ── Placeholders ───────────────────────────────────────────────────────
##
## This file holds no placeholder. A new method's placeholder goes
## here while its module is in development. Delete the placeholder when
## the module exists: `tests/testthat/test-no-duplicate-symbols.R`
## rejects two top-level definitions of one symbol in `R/`. Do not add
## a placeholder for a method that already has a module.
