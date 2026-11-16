## registry_models.R --- the 27 model x data cells.
##
## A cell is `(class, fold_kind, data, model)`: `class` is how the model
## is specified (brms inputs vs a Stan source), `fold_kind` is what one
## fold leaves out (one observation vs one group). Provenance of the data
## and Stan assets is in `inst/manifest/*.csv`, not here.
##
## `data` and `stan` are package-relative paths below `inst/`. The
## constructor validates every entry. Fold helpers are in `R/folds.R`.

## ── SBATCH defaults ───────────────────────────────────────────────────

## Memory is sized from measured job-level MaxRSS (`make mem-audit`), not
## from an approximate general value. Cluster asks for care with memory
## requests, and a request larger than the need blocks node memory for
## other users. Per-fold
## memo entries are purged (`memo_purge_fold()`), so memory does not
## grow with the fold count. Measured peaks (S = 16000 reference rows
## unless noted):
##   Mth_data-Mth_model  ref (cvbridge + MM)  11.5 mean / 12.1 max GB, n=14
##   lsat_data-lsat_model ref                 5.5 / 6.2 (7.2 while running), n=24
##   Mh_data-Mh_model    ref (cvbridge only)  4.5 / 4.9, n=24
##   student_r2d2        ref                 3.1 / 3.4, n=6
##   pupil_group         bfmm S=4000         3.0 / 3.5, n=48
##   verbagg_group       slow S=4000         8.9 / 13.8, n=47 (32G class)
## 16G holds every measured cell; Mth at 76 % has the smallest margin. A cell
## that measures above ~70 % of its class gets its own `resources` entry
## with the evidence, not a larger class.
RESOURCES_SMALL   <- list(mem = "16G", time = "06:00:00", cpus = 2L)
RESOURCES_DEFAULT <- list(mem = "16G", time = "12:00:00", cpus = 4L)
RESOURCES_LARGE   <- list(mem = "32G", time = "12:00:00", cpus = 4L)

## Renamed constants and their current names, for the error that a cells
## file with a renamed constant gets.
.LB_OLD_RESOURCE_NAMES <- c(SBATCH_BRMS_SMALL = "RESOURCES_DEFAULT",
                            SBATCH_BRMS_MEDIUM = "RESOURCES_LARGE",
                            SBATCH_BRMS_LARGE = "RESOURCES_LARGE",
                            SBATCH_STAN_DEFAULT = "RESOURCES_DEFAULT",
                            SBATCH_STAN_SMALL = "RESOURCES_SMALL")

## ── Sampler defaults ──────────────────────────────────────────────────

#' Baseline sampler settings
#'
#' The sampler configuration every cell starts from; a cell overrides
#' single entries through its `sampling` field. The values come from a
#' per-cell MCMC baseline: every cell except `mcycle_gp-accel_gp` is
#' clean at `adapt_delta = 0.8`.
#'
#' `S` is a property of the sweep's purpose (methods 4000, reference
#' methods 16000), not of the cell. The `iter_sampling` default stands
#' for the method `S = 4000`, and [sampling_for()] overrides it from `S`.
#'
#' @format A list with `chains`, `iter_sampling`, `iter_warmup`,
#'   `adapt_delta` and `max_treedepth`.
#' @export
SAMPLING_DEFAULTS <- list(chains = 4L, iter_sampling = 1000L,
                          iter_warmup = 1000L, adapt_delta = 0.8,
                          max_treedepth = 10L)

## ── Registry constructor ──────────────────────────────────────────────

#' Build one model registry entry
#'
#' Validates and fills in one cell of [MODEL_REGISTRY]. Every field the
#' worker, the adapters, the master and the audit read about a cell is
#' declared here; cell-specific behavior is an `adapter_opts` field, not
#' a `model_name ==` branch in a worker.
#'
#' @param id cell id, unique in the registry.
#' @param class `"brms"` (brms inputs + generated Stan) or `"stan"`
#'   (Stan source + Stan data list).
#' @param fold_kind `"loo"` (leave one observation out) or `"logo"`
#'   (leave one group out).
#' @param family observation family, descriptive: every runtime path
#'   resolves the family from the data file, never from this field.
#' @param data path of the cell data. A built-in cell uses a path below
#'   `inst/`, `"extdata/<file>"`; a user cell uses an absolute path, or a
#'   path relative to the directory of its cells file ([read_cells()]) or
#'   to the working directory when it was made in R.
#' @param stan path of the base Stan model, with the same rule:
#'   `"stan/<file>"` for a built-in cell.
#' @param group_col grouping column, required when `fold_kind = "logo"`.
#' @param integration marginalization modes the integrated methods support:
#'   a subset of `"an"` (analytic), `"la"` (Laplace), `"qu"`
#'   (quadrature).
#' @param programs named list of extra Stan sources by role:
#'   `mixis` (mixture-IS fit; `adapter_opts$mixis_mode` then defaults to
#'   `"separate_stan"`), `int` (integrated log-likelihood GQ), `isc`
#'   (split-RQMC importance-sampling correction GQ), `marg` (a fitted
#'   marginal model: integrated bridge and brute force on a LOGO cell,
#'   integrated PSIS on a LOO cell).
#'   Values are paths with the rule of `data` (`"stan/<file>"` for a
#'   built-in cell).
#' @param methods_supported `"all"` or a character vector of method ids.
#' @param resources list with `mem`, `time`, `cpus`: the memory, wall
#'   time and cores of one daemon.
#' @param ... Not used. A renamed field (`sbatch`, `int_stan`, `y_max`)
#'   or an unknown field is an error.
#' @param sampling overrides of [SAMPLING_DEFAULTS].
#' @param adapter_opts cell-specific declared behavior read by the
#'   adapters, e.g. `mixis_mode`, `weights_var`, `gh_nodes`.
#' @param reference `NULL` when the cell has no reference, else
#'   `list(method = <method id>, S = <draws>)`.
#' @param week_long `TRUE` when a full 100-rep sweep of the cell's
#'   reference method costs days; the sweep launch log names such cells.
#' @param notes free-form, one or two sentences.
#' @param p_max optional function of one response value `y`: the largest
#'   value of `p(y | theta)` over all `theta`. It gives the physical bound
#'   of the brute-force truncated-GPD diagnostics (multiplied over the
#'   observations of a LOGO group) and replaces the family table for the
#'   cell. Class `stan` reads the response from the data element `y`.
#'   `adapter_opts$log_lik` (`"gq"` or `"r"`) selects the log-likelihood
#'   path of a brms cell; see `USER_GUIDE.md`.
#' @return A list with all of the above fields.
#' @export
#' @examples
#' e <- model_entry("toy", "brms", "loo", "gaussian",
#'                  "extdata/toy.rds", "stan/toy.stan",
#'                  resources = list(mem = "16G", time = "01:00:00", cpus = 1L))
#' e$fold_kind
model_entry <- function(id, class, fold_kind, family, data, stan,
                        group_col = NULL, integration = character(0),
                        programs = list(), methods_supported = "all",
                        resources = RESOURCES_DEFAULT, sampling = list(),
                        adapter_opts = list(), reference = NULL,
                        week_long = FALSE, notes = "", p_max = NULL, ...) {
  if ("y_max" %in% names(list(...)))
    stop(sprintf("model_entry(%s): the model-entry field `y_max` is named `p_max`",
                 id))
  old_fields <- c(sbatch = "resources", int_stan = "programs")
  old <- intersect(names(list(...)), names(old_fields))
  if (length(old))
    stop(sprintf("model_entry(%s): the field `%s` is now `%s`", id, old[[1L]],
                 old_fields[[old[[1L]]]]))
  if (...length())
    stop(sprintf("model_entry(%s): unknown field(s) %s", id,
                 paste(names(list(...)), collapse = ", ")))
  if (!class %in% c("brms", "stan"))
    stop(sprintf("model_entry(%s): class must be brms or stan, got %s",
                 id, class))
  if (!fold_kind %in% c("loo", "logo"))
    stop(sprintf("model_entry(%s): fold_kind must be loo or logo, got %s",
                 id, fold_kind))
  if (identical(fold_kind, "logo") && is.null(group_col))
    stop(sprintf("model_entry(%s): fold_kind = logo needs group_col", id))
  if (length(integration) > 0 && !all(integration %in% c("an", "la", "qu")))
    stop(sprintf("model_entry(%s): integration must be an/la/qu, got %s",
                 id, paste(integration, collapse = ",")))
  if (length(programs) > 0 && is.null(names(programs)))
    stop(sprintf("model_entry(%s): programs must be named by role", id))
  old_roles <- c(mixture = "mixis", intloo = "int", isc_gq = "isc",
                 marginal = "marg", intpsis = "marg")
  hit <- intersect(names(programs), names(old_roles))
  if (length(hit))
    stop(sprintf("model_entry(%s): the program role `%s` is now `%s`", id,
                 hit[[1L]], old_roles[[hit[[1L]]]]))
  bad <- setdiff(names(programs), METHOD_PROGRAM_ROLES)
  if (length(bad))
    stop(sprintf("model_entry(%s): unknown program role(s) %s; the roles are %s",
                 id, paste(bad, collapse = ", "),
                 paste(METHOD_PROGRAM_ROLES, collapse = ", ")))
  old_opts <- c(intpsis_data = "marg_data", marginal_n_gh = "marg_gh_nodes")
  hit <- intersect(names(adapter_opts), names(old_opts))
  if (length(hit))
    stop(sprintf("model_entry(%s): adapter_opts$%s is now adapter_opts$%s", id,
                 hit[[1L]], old_opts[[hit[[1L]]]]))
  ## A mixture program implies the separate-program mixture fit. `[[`
  ## reads the exact name; `$` also matches a name with the same start.
  if (!is.null(programs[["mixis"]]) && is.null(adapter_opts[["mixis_mode"]]))
    adapter_opts$mixis_mode <- "separate_stan"
  if (!is.null(reference) && is.null(reference$method))
    stop(sprintf("model_entry(%s): reference needs a $method", id))
  if (!all(c("mem", "time", "cpus") %in% names(resources)))
    stop(sprintf("model_entry(%s): resources needs mem, time, cpus", id))
  if (!is.null(p_max) && !is.function(p_max))
    stop(sprintf("model_entry(%s): p_max must be a function of one response value", id))
  ## `[[` with exact matching: `$log_lik` would also match `log_lik_upars`.
  ll_path <- adapter_opts[["log_lik", exact = TRUE]]
  if (!is.null(ll_path) && !ll_path %in% c("gq", "r"))
    stop(sprintf("model_entry(%s): adapter_opts$log_lik must be \"gq\" or \"r\"", id))
  out <- list(id = id, class = class, fold_kind = fold_kind, family = family,
              data = data, stan = stan, group_col = group_col,
              integration = integration, programs = programs,
              methods_supported = methods_supported, resources = resources,
              sampling = sampling, adapter_opts = adapter_opts,
              reference = reference, week_long = week_long, notes = notes)
  ## Only a cell with a bound carries the field: the built-in entries
  ## keep their fields (and their manifest hashes) unchanged.
  if (!is.null(p_max)) out$p_max <- p_max
  out
}

## Reference shorthand. The canonical reference S is 16000 on every
## cell.
ref_entry <- function(method, S = 16000L) list(method = method, S = S)

## ── The registry ──────────────────────────────────────────────────────

#' The 27 model x data cells
#'
#' A named list of [model_entry()] results, keyed by cell id: 8
#' `brms`/`loo` cells, 12 `brms`/`logo` cells and 7 `stan`/`loo` cells.
#' Look entries up with [resolve_model()] rather than indexing, so an
#' unknown id fails with the list of valid ids.
#'
#' Reference methods (policy in REFERENCES.md §3 and §4):
#' `cvbridge_mm` everywhere except `roaches` (`psis_marg`), `roaches_p` and
#' `phase3` (plain `cvbridge`), `phase2a` (`cvbridge_mmall`),
#' `pupil_group` (`mlbridge_marg`), `pupil_sigma_group` (`cvbridge_marg`),
#' and the three `verbagg_m*` cells, which have none.
#'
#' @format A named list of 27 lists; see [model_entry()] for the fields.
#' @export
MODEL_REGISTRY <- list(

  ## ─── brms LOO cells ─────────────────────────────────────────────

  sleep = model_entry(
    id = "sleep", class = "brms", fold_kind = "loo", family = "gaussian",
    data = "extdata/sleep_brms.rds", stan = "stan/sleep_brms_w.stan",
    integration = "an",
    programs = list(mixis = "stan/sleep_brms_wm.stan",
                    int  = "stan/sleep_brms_integrate_loo.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    notes = "lme4::sleepstudy, gaussian reaction times."
  ),

  sleep_t = model_entry(
    id = "sleep_t", class = "brms", fold_kind = "loo", family = "student",
    data = "extdata/sleep_t_brms.rds", stan = "stan/sleep_t_brms_w.stan",
    integration = "qu",
    programs = list(mixis = "stan/sleep_t_brms_wm.stan",
                    int  = "stan/sleep_t_brms_integrate_loo_gh.stan"),
    resources = RESOURCES_DEFAULT,
    ## The only integrated-LOO source for this cell is the GH-120
    ## variant; there is no plain `sleep_t_brms_integrate_loo.stan`
    ## (`inst/manifest/README.md`).
    adapter_opts = list(mixis_mode = "separate_stan", gh_nodes = 120L),
    reference = ref_entry("cvbridge_mm"),
    notes = "sleepstudy with a student-t outcome (heavy tails stress brute)."
  ),

  nabiximols = model_entry(
    id = "nabiximols", class = "brms", fold_kind = "loo",
    family = "beta_binomial",
    integration = "qu",
    data = "extdata/nabiximols_brms.rds",
    stan = "stan/nabiximols_brms_w.stan",
    ## The integrated log-likelihood uses moment-matched Gauss-Hermite with 80
    ## nodes (`bb_gh_marginal.stanfunctions`; worst |Δ log_lik| 5.2e-6
    ## over the full data and all 105 leave-one-group-out sets). The
    ## `integrate_1d` program `nabiximols_brms_integrate_loo.stan` is kept
    ## for timing comparisons only.
    programs = list(mixis = "stan/nabiximols_brms_wm.stan",
                    int  = "stan/nabiximols_brms_integrate_loo_gh.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan", gh_nodes = 80L),
    reference = ref_entry("cvbridge_mm"),
    notes = "nabiximols clinical trial, beta-binomial counts."
  ),

  voice = model_entry(
    id = "voice", class = "brms", fold_kind = "loo", family = "bernoulli",
    data = "extdata/voice_brms.rds", stan = "stan/voice_horseshoe_w.stan",
    ## No mixture file: `voice_horseshoe_w.stan` has the `mixis`
    ## data flag itself, so base and mixture are one program.
    programs = list(),
    resources = list(mem = "32G", time = "24:00:00", cpus = 4L),
    ## The cell-specific behavior of `voice` (no brms model, horseshoe
    ## standata builder) as declared fields.
    adapter_opts = list(
      uses_brms = FALSE,
      mixis_mode = "data_flag",
      mixture_stan = "stan/voice_horseshoe_w.stan",
      standata_builder = "horseshoe",
      standata_vars = c("N", "P", "X", "y", "w", "scale_global", "mixis"),
      weights_var = "w",
      p0 = 10L,
      family_name = "binomial",
      log_lik_upars = "bernoulli_logit_beta"),
    reference = ref_entry("cvbridge_mm"),
    notes = "312-predictor regularized-horseshoe bernoulli; hand-coded Stan, no brms path."
  ),

  roaches = model_entry(
    id = "roaches", class = "brms", fold_kind = "loo", family = "poisson",
    data = "extdata/roaches_brms.rds", stan = "stan/roaches_brms_w.stan",
    ## `int`: the per-observation varying intercept integrated out by
    ## 1-D quadrature (`integrate_1d`), on the draws of this cell's fits.
    integration = "qu",
    programs = list(mixis = "stan/roaches_brms_wm.stan",
                    marg = "stan/poisson_vi_integrate.stan",
                    int  = "stan/roaches_brms_integrate_loo.stan"),
    resources = RESOURCES_LARGE,
    ## The integrated-PSIS reference is fitted on a third data source
    ## (sqrt(roach1) covariate), stored in inst/extdata.
    adapter_opts = list(mixis_mode = "separate_stan",
                        marg_data = "extdata/roaches_intpsis.rds"),
    reference = ref_entry("psis_marg"),
    notes = paste0("262 roach counts; Poisson with a per-observation ",
                   "varying intercept (1 | obs_id). The bridge sampler has a ",
                   "known conditional log_lik offset here, hence the ",
                   "integrated-PSIS reference.")
  ),

  roaches_nb = model_entry(
    id = "roaches_nb", class = "brms", fold_kind = "loo",
    family = "negbinomial",
    data = "extdata/roaches_nb_brms.rds",
    stan = "stan/roaches_nb_brms_w.stan",
    programs = list(mixis = "stan/roaches_nb_brms_wm.stan"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    notes = "roaches with a negative-binomial parametrization, no varying intercept."
  ),

  roaches_p = model_entry(
    id = "roaches_p", class = "brms", fold_kind = "loo", family = "poisson",
    data = "extdata/roaches_p_brms.rds",
    stan = "stan/roaches_p_brms_w.stan",
    programs = list(mixis = "stan/roaches_p_brms_wm.stan"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "separate_stan"),
    ## Plain bridge, no moment-matching rescue: the rescue applies to 0.09 %
    ## of folds and changes the reference by 0.005 nat (REFERENCES.md §4.2).
    reference = ref_entry("cvbridge"),
    notes = "roaches with a Poisson outcome and no varying intercept (misspecified)."
  ),

  student_r2d2 = model_entry(
    id = "student_r2d2", class = "brms", fold_kind = "loo",
    family = "gaussian",
    data = "extdata/student_r2d2_brms.rds",
    stan = "stan/student_r2d2_brms_w.stan",
    programs = list(mixis = "stan/student_r2d2_brms_wm.stan"),
    resources = RESOURCES_DEFAULT,
    ## `simplex[Kscales] R2D2_phi` sums to 1 only to ~1e-8 at CmdStan's
    ## default 8 significant digits, which fails Stan's constraint
    ## tolerance and gives NA in every method that unconstrains draws.
    adapter_opts = list(mixis_mode = "separate_stan", sig_figs = 18L),
    reference = ref_entry("cvbridge_mm"),
    notes = paste0("407 students, median math grade ~ 26 standardized ",
                   "predictors, R2D2(1/3, 3, 1/2) prior; a 100 %-trust PSIS ",
                   "calibration cell (max k_psis 0.30).")
  ),

  ## ─── brms LOGO cells ────────────────────────────────────────────
  ## Data and base Stan are shared with the LOO cell; only the mixture,
  ## ISC and marginal sources are group-specific.

  sleep_group = model_entry(
    id = "sleep_group", class = "brms", fold_kind = "logo",
    family = "gaussian", group_col = "Subject",
    data = "extdata/sleep_brms.rds", stan = "stan/sleep_brms_w.stan",
    integration = "an",
    programs = list(mixis = "stan/sleep_group_wm.stan",
                    int  = "stan/sleep_brms_integrate_loo.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    notes = "sleep LOGO; 18 subjects = 18 folds; gaussian, so the marginal is analytic."
  ),

  sleep_t_group = model_entry(
    id = "sleep_t_group", class = "brms", fold_kind = "logo",
    family = "student", group_col = "Subject",
    data = "extdata/sleep_t_brms.rds", stan = "stan/sleep_t_brms_w.stan",
    integration = "qu",
    programs = list(mixis = "stan/sleep_t_group_wm.stan",
                    int  = "stan/sleep_t_brms_integrate_loo_gh.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan", gh_nodes = 120L),
    reference = ref_entry("cvbridge_mm"),
    notes = paste0("sleep_t LOGO; 18 subjects = 18 folds; heavy-tailed twin ",
                   "of sleep_group. Non-log-concave, so quadrature only, no Laplace.")
  ),

  nabiximols_group = model_entry(
    id = "nabiximols_group", class = "brms", fold_kind = "logo",
    family = "beta_binomial", group_col = "id",
    data = "extdata/nabiximols_brms.rds",
    stan = "stan/nabiximols_brms_w.stan",
    integration = "qu",
    ## Same integrated program and rule as `nabiximols` (GH, 80 nodes).
    programs = list(mixis = "stan/nabiximols_group_wm.stan",
                    int  = "stan/nabiximols_brms_integrate_loo_gh.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan", gh_nodes = 80L),
    reference = ref_entry("cvbridge_mm"),
    notes = "nabiximols LOGO; 105 patients = 105 folds; M_1 = 1, so 1-D quadrature."
  ),

  verbagg_group = model_entry(
    id = "verbagg_group", class = "brms", fold_kind = "logo",
    family = "cumulative", group_col = "id",
    data = "extdata/verbagg_brms.rds", stan = "stan/verbagg_brms_w.stan",
    integration = "la",
    programs = list(mixis = "stan/verbagg_group_wm.stan",
                    int  = "stan/verbagg_brms_integrate_loo.stan",
                    isc  = "stan/verbagg_group_la_isc_gq_ext.stan"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    week_long = TRUE,
    notes = paste0("lme4::VerbAgg LOGO, correlated group effects; 316 ",
                   "subjects = 316 folds. Reference sweep is ~8 days on 100 workers.")
  ),

  ## The three `verbagg_m*` cells are a separate nested sequence
  ## M1 subset M2 subset M3 in group-level richness, uncorrelated (`||`)
  ## random effects, shared 13-coefficient population part. No reference
  ## method and no mixture Stan source: the intended comparison is
  ## psis_int_la vs psis_int_la_isc, i.e. the size of the correction.

  verbagg_m1_group = model_entry(
    id = "verbagg_m1_group", class = "brms", fold_kind = "logo",
    family = "cumulative", group_col = "id",
    data = "extdata/verbagg_m1_brms.rds",
    stan = "stan/verbagg_m1_brms_w.stan",
    integration = "la",
    programs = list(int = "stan/verbagg_m1_brms_integrate_loo.stan",
                    isc = "stan/verbagg_m1_group_la_isc_gq_ext.stan"),
    methods_supported = c("psis", "psis_int_la", "psis_int_la_isc"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "none"),
    reference = NULL,
    week_long = TRUE,
    notes = paste0("non-default cell, no reference. (btype || id), M_1 = 3 ",
                   "uncorrelated; 316 folds; psis_int_la + _isc methods only.")
  ),

  verbagg_m2_group = model_entry(
    id = "verbagg_m2_group", class = "brms", fold_kind = "logo",
    family = "cumulative", group_col = "id",
    data = "extdata/verbagg_m2_brms.rds",
    stan = "stan/verbagg_m2_brms_w.stan",
    integration = "la",
    programs = list(int = "stan/verbagg_m2_brms_integrate_loo.stan",
                    isc = "stan/verbagg_m2_group_la_isc_gq_ext.stan"),
    methods_supported = c("psis", "psis_int_la", "psis_int_la_isc"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "none"),
    reference = NULL,
    week_long = TRUE,
    notes = paste0("non-default cell, no reference. (btype + mode + situ || id), ",
                   "M_1 = 5 uncorrelated; 316 folds; psis_int_la + _isc methods only.")
  ),

  verbagg_m3_group = model_entry(
    id = "verbagg_m3_group", class = "brms", fold_kind = "logo",
    family = "cumulative", group_col = "id",
    data = "extdata/verbagg_m3_brms.rds",
    stan = "stan/verbagg_m3_brms_w.stan",
    integration = "la",
    programs = list(int = "stan/verbagg_m3_brms_integrate_loo.stan",
                    isc = "stan/verbagg_m3_group_la_isc_gq_ext.stan"),
    methods_supported = c("psis", "psis_int_la", "psis_int_la_isc"),
    resources = list(mem = "64G", time = "24:00:00", cpus = 4L),
    adapter_opts = list(mixis_mode = "none"),
    reference = NULL,
    week_long = TRUE,
    notes = paste0("non-default cell, no reference. (btype * mode * situ || id), ",
                   "M_1 = 12 uncorrelated; 316 folds. Largest M_1 in the project ",
                   "and inner cost is ~O(M_1^2), hence the larger resources.")
  ),

  gcse_n_group = model_entry(
    id = "gcse_n_group", class = "brms", fold_kind = "logo",
    family = "gaussian", group_col = "school",
    data = "extdata/gcse_n_brms.rds", stan = "stan/gcse_n_brms_w.stan",
    integration = "an",
    programs = list(mixis = "stan/gcse_n_group_wm.stan",
                    int  = "stan/gcse_n_brms_integrate_loo.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    notes = "GCSE course score (gaussian); 73 schools; (female | school)."
  ),

  gcse_bb_group = model_entry(
    id = "gcse_bb_group", class = "brms", fold_kind = "logo",
    family = "beta_binomial", group_col = "school",
    data = "extdata/gcse_bb_brms.rds", stan = "stan/gcse_bb_brms_w.stan",
    integration = c("qu", "la"),
    ## The `qu` branch uses moment-matched Gauss-Hermite with 80 nodes
    ## (`bb_gh_marginal.stanfunctions`). Accuracy check on the full-fit
    ## draws of rep 1 against `integrate_1d` at reltol 1e-8: max per-fold
    ## |Δ elpd| 1.6e-8 (160 nodes: 2.4e-11). The `integrate_1d` program
    ## `gcse_bb_brms_integrate_loo.stan` is kept for timing comparisons.
    programs = list(mixis = "stan/gcse_bb_group_wm.stan",
                    int  = "stan/gcse_bb_brms_integrate_loo_gh.stan",
                    isc  = "stan/gcse_bb_group_la_isc_gq_ext.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan", gh_nodes = 80L),
    reference = ref_entry("cvbridge_mm"),
    notes = paste0("GCSE course_rounded (beta-binomial, trials = 100); 73 ",
                   "schools; (1 | school). M_1 = 1 and log-concave, so both ",
                   "quadrature and Laplace are available.")
  ),

  bangladesh_group = model_entry(
    id = "bangladesh_group", class = "brms", fold_kind = "logo",
    family = "bernoulli", group_col = "district",
    data = "extdata/bangladesh_brms.rds",
    stan = "stan/bangladesh_brms_w.stan",
    integration = "la",
    programs = list(mixis = "stan/bangladesh_group_wm.stan",
                    int  = "stan/bangladesh_brms_integrate_loo.stan",
                    isc  = "stan/bangladesh_group_la_isc_gq_ext.stan"),
    resources = RESOURCES_LARGE,
    adapter_opts = list(mixis_mode = "separate_stan"),
    reference = ref_entry("cvbridge_mm"),
    notes = paste0("bangladesh contraception; 60 districts; (urban | district). ",
                   "M_1 = 2 with 2-D quadrature deferred, so Laplace only.")
  ),

  pupil_group = model_entry(
    id = "pupil_group", class = "brms", fold_kind = "logo",
    family = "gaussian", group_col = "subj",
    data = "extdata/pupil_brms.rds", stan = "stan/pupil_brms_w.stan",
    integration = "an",
    programs = list(mixis  = "stan/pupil_group_wm.stan",
                    int   = "stan/pupil_brms_integrate_loo.stan",
                    marg = "stan/pupil_group_marginal_w.stan"),
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "separate_stan"),
    ## The conditional bridge is cross-density disjoint on this
    ## high-leverage cell (usable on only 1-2 of 20 folds; the trust rule
    ## flags the others); bridging the two marginal posteriors gives
    ## sufficient overlap.
    reference = ref_entry("mlbridge_marg"),
    notes = "pupil size (gaussian); 20 subjects, ~111 obs each; (load | subj)."
  ),

  pupil_sigma_group = model_entry(
    id = "pupil_sigma_group", class = "brms", fold_kind = "logo",
    family = "gaussian", group_col = "subj",
    data = "extdata/pupil_sigma_brms.rds",
    stan = "stan/pupil_sigma_brms_w.stan",
    integration = "an",
    programs = list(mixis  = "stan/pupil_sigma_group_wm.stan",
                    int   = "stan/pupil_sigma_brms_integrate_loo.stan",
                    marg = "stan/pupil_sigma_group_marginal_w.stan"),
    resources = RESOURCES_DEFAULT,
    ## The distributional-sigma random effect is the Stan data variable
    ## `Z_2_sigma_1`, with the three companion variables named here.
    ## The mode-centered adaptive Gauss-Hermite
    ## rule over log-sigma is in the marginal and integrated-LOO Stan
    ## files; both take their nodes from the standata. With 15 nodes the
    ## max cell error is 3.8e-6 nat against a 2048-node high-accuracy
    ## value, ~5000x smaller than the reference cross-rep sd (0.0201).
    ## The marginal model then samples about 2x faster than with 64 nodes.
    ## Every arm of the cell uses the same count.
    adapter_opts = list(mixis_mode = "separate_stan",
                        sigma_re = "Z_2_sigma_1",
                        sigma_group_index = "J_2",
                        sigma_intercept = "Intercept_sigma",
                        sigma_re_par = "r_2_sigma_1",
                        marg_gh_nodes = 15L),
    reference = ref_entry("cvbridge_marg"),
    notes = paste0("pupil size with distributional sigma ~ (1 | subj); 20 ",
                   "subjects. mu integrated analytically given log-sigma, then ",
                   "Gauss-Hermite over the log-sigma group effect.")
  ),

  ## ─── stan LOO cells ─────────────────────────────────────────────
  ## Stan source + Stan data list, no brms involvement. `mixis` is a
  ## data flag inside the base program, so there is no mixture file.

  `Mh_data-Mh_model` = model_entry(
    id = "Mh_data-Mh_model", class = "stan", fold_kind = "loo",
    family = "binomial",
    data = "extdata/Mh_data-Mh_model_data.rds",
    stan = "stan/Mh_data-Mh_model.stan",
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "data_flag"),
    reference = ref_entry("cvbridge_mm"),
    notes = "capture-recapture with individual heterogeneity; binomial resightings."
  ),

  `Mtbh_data-Mtbh_model` = model_entry(
    id = "Mtbh_data-Mtbh_model", class = "stan", fold_kind = "loo",
    family = "binomial",
    data = "extdata/Mtbh_data-Mtbh_model_data.rds",
    stan = "stan/Mtbh_data-Mtbh_model.stan",
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "data_flag"),
    reference = ref_entry("cvbridge_mm"),
    notes = "capture-recapture with time, behaviour and heterogeneity effects."
  ),

  `Mth_data-Mth_model` = model_entry(
    id = "Mth_data-Mth_model", class = "stan", fold_kind = "loo",
    family = "binomial",
    data = "extdata/Mth_data-Mth_model_data.rds",
    stan = "stan/Mth_data-Mth_model.stan",
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "data_flag"),
    reference = ref_entry("cvbridge_mm"),
    notes = "capture-recapture with time and heterogeneity effects."
  ),

  `lsat_data-lsat_model` = model_entry(
    id = "lsat_data-lsat_model", class = "stan", fold_kind = "loo",
    family = "bernoulli",
    data = "extdata/lsat_data-lsat_model_data.rds",
    stan = "stan/lsat_data-lsat_model.stan",
    resources = RESOURCES_DEFAULT,
    adapter_opts = list(mixis_mode = "data_flag"),
    reference = ref_entry("cvbridge_mm"),
    week_long = TRUE,
    notes = "Rasch model for LSAT items; 1000 folds, ~2.7 days per reference sweep."
  ),

  `mcycle_gp-accel_gp` = model_entry(
    id = "mcycle_gp-accel_gp", class = "stan", fold_kind = "loo",
    family = "gaussian",
    data = "extdata/mcycle_gp-accel_gp_data.rds",
    stan = "stan/mcycle_gp-accel_gp.stan",
    resources = RESOURCES_DEFAULT,
    sampling = list(adapt_delta = 0.99),
    adapter_opts = list(mixis_mode = "data_flag"),
    reference = ref_entry("cvbridge_mm"),
    notes = paste0("Gaussian-process regression on motorcycle acceleration; ",
                   "133 folds. Length-scales need a tight step, so adapt_delta ",
                   "0.99, and it still saturates max_treedepth.")
  ),

  phase2a = model_entry(
    id = "phase2a", class = "stan", fold_kind = "loo", family = "poisson",
    ## `_w`: the program has a `weights` vector, so a fold is a zeroed
    ## weight as in every other stan cell (`R/adapter_stan.R`). With
    ## `weights = 1` it is the unweighted Paananen et al. target.
    data = "extdata/phase2a.rds", stan = "stan/exp2_paananen_w.stan",
    resources = RESOURCES_SMALL,
    sampling = list(adapt_delta = 0.95, max_treedepth = 12L),
    adapter_opts = list(mixis_mode = "data_flag"),
    ## The plain bridge is wrong by about 50 nat here, and the bridge
    ## trust rule does not detect it. So this cell keeps the moment-matched
    ## method on every fold. It is the one cell where `cvbridge_mmall` is
    ## the reference.
    reference = ref_entry("cvbridge_mmall"),
    notes = paste0("Paananen et al. experiment 2: Poisson regression on the ",
                   "roach data with rescaled roach1, an intentionally ",
                   "catastrophic brute-force cell. The family is poisson: ",
                   "exp2_paananen.stan uses poisson_log.")
  ),

  phase3 = model_entry(
    id = "phase3", class = "stan", fold_kind = "loo", family = "gaussian",
    ## `_w`, as for phase2a: the weights version of the same program.
    data = "extdata/phase3.rds", stan = "stan/exp3_linreg_w.stan",
    resources = RESOURCES_SMALL,
    sampling = list(adapt_delta = 0.95, max_treedepth = 12L),
    adapter_opts = list(mixis_mode = "data_flag"),
    ## Plain bridge: the bridge trust rule flags 0 of 6000 folds, so the
    ## composite gives exactly the same values as the plain method.
    reference = ref_entry("cvbridge"),
    notes = paste0("Paananen et al. experiment 3: linear regression with ",
                   "correlated predictors and a horseshoe prior. The dataset is ",
                   "frozen once because the generator is not reproducible ",
                   "across CPUs.")
  )
)

## ── Helper API ────────────────────────────────────────────────────────

#' Registry cell ids
#'
#' The 27 built-in ids in registry order, then, inside a call that was
#' given user cells (`model_entry()` objects), their ids.
#'
#' @return Character vector of cell ids.
#' @export
#' @examples
#' length(registry_ids())
registry_ids <- function() c(names(MODEL_REGISTRY), names(.lb_user_cells()))

#' Look up a cell, or fail with the valid ids
#'
#' The only supported way to get a registry entry: a typo returns an
#' error naming every valid id instead of `NULL` that fails later in a
#' worker.
#'
#' The built-in registry is searched first, then the user cells that the
#' current call was given (`model_entry()` objects, for example from
#' [read_cells()]).
#'
#' @param id cell id, or an entry (returned unchanged, so callers can
#'   accept either).
#' @return The [model_entry()] list for `id`.
#' @export
#' @examples
#' resolve_model("sleep")$fold_kind
resolve_model <- function(id) {
  if (is.list(id)) return(id)
  spec <- .lb_find_cell(id)
  if (is.null(spec))
    stop(sprintf(paste0("Unknown model id: %s (not in MODEL_REGISTRY, and no ",
                        "model_entry() with this id was given). Known ids: %s"),
                 paste(format(id), collapse = " "),
                 paste(registry_ids(), collapse = ", ")))
  spec
}

#' Data-file basename of a cell
#'
#' The stem the cell's data and base Stan files are named after, which
#' is the cell id except for `brms`/`logo` cells, where the LOO cell's
#' assets are reused: `sleep_group` -> `sleep`. This is the one
#' definition; every consumer calls it.
#'
#' Output paths do not use this: [resume_dir_for()] names directories
#' after the cell id.
#'
#' @param spec cell id or registry entry.
#' @return A single string.
#' @export
#' @examples
#' basename_for_cell("sleep_group")
#' basename_for_cell("roaches")
basename_for_cell <- function(spec) {
  spec <- resolve_model(spec)
  if (identical(spec$class, "brms") && identical(spec$fold_kind, "logo"))
    return(sub("_group$", "", spec$id))
  spec$id
}

## ── CSV precision of a cell ───────────────────────────────────────────

## The significant digits that CmdStan writes without `sig_figs`. A
## sampler record without the field therefore means this value
## (`lb_sampler_conflict()` compares it that way).
LB_CMDSTAN_SIG_FIGS <- 8L

## The significant digits that a `cholesky_factor_corr` parameter needs
## in the fit CSV.
##
## Stan checks every row of a `cholesky_factor_corr` for unit length
## (tolerance 1e-8) when it reads draws back
## (`cholesky_corr_free`, Stan Math 5.4 / CmdStan 2.40). At 8
## significant digits, the CmdStan default, part of the draws of such a
## cell fail that check, and `fit$unconstrain_draws()` and a standalone
## generated-quantities run stop with "cholesky_corr_free: x is not a
## valid unit vector". Every bridge, moment-matching and integrated
## method reads draws back, so the cell needs the full precision of a
## double: 18 digits.
LB_SIG_FIGS_CHOLESKY <- 18L

## Does a Stan program declare a `cholesky_factor_corr` parameter? Read
## from the source, so no compiler is needed. The `parameters` block is
## the scope that `unconstrain_draws()` reads. The answer is cached per
## file and modification time: `sampling_for()` runs once per task, and
## a rebuilt program is read again.
.lb_chol_corr_cache <- new.env(parent = emptyenv())

#' @noRd
.lb_stan_has_cholesky_corr <- function(path) {
  if (!length(path) || is.na(path[[1L]]) || !file.exists(path)) return(FALSE)
  key <- sprintf("%s|%s", normalizePath(path, mustWork = FALSE),
                 format(file.info(path)$mtime))
  hit <- get0(key, envir = .lb_chol_corr_cache, inherits = FALSE)
  if (!is.null(hit)) return(hit)
  par <- .lb_stan_block(.lb_stan_lines(path), "parameters")
  out <- any(grepl("(^|[^A-Za-z0-9_.])cholesky_factor_corr([^A-Za-z0-9_]|$)",
                   par))
  assign(key, out, envir = .lb_chol_corr_cache)
  out
}

## The same question for a cell: its base program (`spec$stan`) and
## every program of `programs` (`mixis`, `int`, `isc`, `marg`). A fit of
## any of them, and a generated-quantities run of any of them, reads the
## draws back, so one program with the parameter sets the precision of
## the cell. FALSE when the cell declares no program and when no file is
## readable.
#' @noRd
.lb_cell_has_cholesky_corr <- function(spec) {
  rel <- as.character(c(spec$stan %||% character(0),
                        unlist(spec$programs %||% list(), use.names = FALSE)))
  rel <- rel[!is.na(rel) & nzchar(rel)]
  if (!length(rel)) return(FALSE)
  any(vapply(rel, function(r)
    .lb_stan_has_cholesky_corr(.lb_cell_path(spec, r)), logical(1)))
}

## The `sig_figs` that the registry entry of a cell declares, or NULL.
## The `cholesky_factor_corr` rule is not part of it: a manifest without
## a sampler record does not state the precision of its output, so
## `lb_sampler_conflict()` attributes only a declared value to it.
#' @noRd
.lb_cell_registry_sig_figs <- function(spec) {
  spec <- resolve_model(spec)
  sf <- spec$sampling$sig_figs %||% spec$adapter_opts$sig_figs %||% NULL
  if (is.null(sf)) NULL else as.integer(sf)
}

## The CSV precision of a cell for a `$generate_quantities()` call:
## the value of its sampler, or NULL when the cell declares none (the
## CmdStan default then applies). `spec` may be a cell id, a registry
## entry or NULL; an unknown id gives NULL.
#' @noRd
.lb_gq_sig_figs <- function(spec) {
  if (is.character(spec)) {
    if (!length(spec) || is.na(spec[[1L]])) return(NULL)
    spec <- .lb_find_cell(spec[[1L]])
  }
  if (is.null(spec)) return(NULL)
  sampling_for(spec)$sig_figs
}

#' Sampler settings for a cell
#'
#' [SAMPLING_DEFAULTS] with the cell's `sampling` overrides applied, and
#' `iter_sampling` set from `S` when given. One place to answer "what
#' does this cell sample with?".
#'
#' @param spec cell id or registry entry.
#' @param S total post-warmup draws for this run (4000 for methods,
#'   16000 for reference methods); `NULL` keeps the default
#'   `iter_sampling`. Must be a multiple of `chains`.
#' @return A list with `chains`, `iter_sampling`, `iter_warmup`,
#'   `adapt_delta` and `max_treedepth`, plus `sig_figs` when the cell
#'   needs a CSV precision: the value of its registry entry, else 18
#'   ([LB_SIG_FIGS_CHOLESKY]) when a program of the cell declares a
#'   `cholesky_factor_corr` parameter.
#' @export
#' @examples
#' sampling_for("mcycle_gp-accel_gp", S = 16000)
sampling_for <- function(spec, S = NULL) {
  spec <- resolve_model(spec)
  out <- utils::modifyList(SAMPLING_DEFAULTS, spec$sampling)
  if (!is.null(S)) {
    S <- as.integer(S)
    if (S %% out$chains != 0L)
      stop(sprintf("sampling_for(%s): S = %d is not a multiple of chains = %d",
                   spec$id, S, out$chains))
    out$iter_sampling <- as.integer(S / out$chains)
  }
  keep <- c("chains", "iter_sampling", "iter_warmup", "adapt_delta",
            "max_treedepth")
  ## `sig_figs` is a CSV-precision option, not a sampler tuning
  ## parameter, so a cell may declare it in `sampling` or in
  ## `adapter_opts`. It must reach `fit_one_target()` either way.
  ## The R2D2 prior of student_r2d2 has a simplex. At the CmdStan default
  ## of 8 significant figures its components sum to 1 only within 1e-8.
  ## `unconstrain_variables()` then throws ("Simplex variable is not a
  ## valid simplex") in every bridge and moment-matching call, and every
  ## task of the cell fails.
  ##
  ## A cell whose base program declares a `cholesky_factor_corr`
  ## parameter needs the same precision, for the same reason
  ## ([LB_SIG_FIGS_CHOLESKY]). The cell's own value comes first, so a
  ## registry entry and a launch can set another one.
  sf <- .lb_cell_registry_sig_figs(spec) %||%
    (if (.lb_cell_has_cholesky_corr(spec)) LB_SIG_FIGS_CHOLESKY else NULL)
  if (!is.null(sf)) {
    out$sig_figs <- as.integer(sf)
    keep <- c(keep, "sig_figs")
  }
  out[keep]
}

#' Cells of one class
#'
#' @param class `"brms"` or `"stan"`.
#' @param fold_kind optional `"loo"` / `"logo"` filter.
#' @return Character vector of cell ids.
#' @export
#' @examples
#' cells_of_class("stan")
#' cells_of_class("brms", "logo")
cells_of_class <- function(class, fold_kind = NULL) {
  keep <- vapply(MODEL_REGISTRY, function(s)
    identical(s$class, class) &&
      (is.null(fold_kind) || identical(s$fold_kind, fold_kind)),
    logical(1))
  names(MODEL_REGISTRY)[keep]
}
