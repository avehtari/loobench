## fit.R --- one sampling protocol for every fit site.
##
## Every fit goes through `fit_one_target()`: one init policy, one
## retry behavior, per-cell sampler settings from the registry. The
## file also holds the Pathfinder configuration and the per-daemon
## model cache.
##
## The file guards three failure modes that give no error, each at the
## line it protects: a Pathfinder configuration that is too small
## (`history_size`), a fallback to random inits that is not visible
## later (the code records `init_kind` and does not infer it), and a
## pre-compiled executable without model methods
## (`compile_model_methods` needs `force_recompile`).

## ── Seeds ─────────────────────────────────────────────────────────────

## Base offset of every seed of the package.
LB_SEED_BASE <- 24877L

## Width of one cell's seed block. Larger than any target term below, so
## two cells cannot share a seed.
LB_SEED_CELL_BLOCK <- 4000000L

## djb2 string hash, folded to [0, 2^20). Deterministic across platforms
## and R versions: plain integer arithmetic on code points, no hashing
## package, no locale dependency.
.lb_str_hash <- function(x) {
  h <- 5381
  for (ch in utf8ToInt(as.character(x))) h <- (h * 33 + ch) %% 1048576
  as.integer(h)
}

#' Deterministic MCMC seed for one (cell, rep, target)
#'
#' The seed of every fit in the package. Deterministic, so a rerun of one
#' rep reproduces its draws, and two concurrent tasks of the same rep
#' agree on the full fit.
#'
#' The formula is
#'
#' ```
#' seed = LB_SEED_BASE (24877) + cell_block + target_term
#' cell_block  = (djb2(cell id) %% 256) * 4000000
#' target_term = rep_id                            ("full")
#'             = 2000000 + rep_id                  ("mix")
#'             = 10000 + rep_id * 1000 + fold      (a fold id)
#' ```
#'
#' Two design points:
#'
#' * the cell block. One function serves every cell, so an identical
#'   seed across cells would correlate reps that the audit treats as
#'   independent.
#' * `"mix"` at 2000000. A smaller offset such as 100000 collides with
#'   the fold term (rep 90 fold 1).
#'
#' The bounds (`rep_id <= 999`, `fold <= 1000`) make the formula
#' injective. The function checks both; the largest cell in the registry
#' has 1000 folds (`lsat_data-lsat_model`).
#'
#' @param spec Cell id or registry entry, as accepted by
#'   [resolve_model()].
#' @param rep_id Rep index, `0 <= rep_id <= 999`.
#' @param target `"full"` (the full fit), `"mix"` (the mixture-IS
#'   fit) or a fold id in `1:1000`.
#' @return A single integer seed, in `1:.Machine$integer.max`.
#' @export
#' @examples
#' seed_for("sleep", 1, "full")
#' seed_for("sleep", 1, 12)
#' seed_for("sleep", 1, "mix")
seed_for <- function(spec, rep_id, target) {
  spec <- resolve_model(spec)
  rep_id <- suppressWarnings(as.integer(rep_id))
  if (is.na(rep_id) || rep_id < 0L || rep_id > 999L)
    stop(sprintf("seed_for(%s): rep_id must be in 0:999, got %s",
                 spec$id, format(rep_id)))
  term <- if (identical(target, "full")) {
    rep_id
  } else if (identical(target, "mix")) {
    2000000L + rep_id
  } else {
    fold <- suppressWarnings(as.integer(target))
    if (is.na(fold))
      stop(sprintf("seed_for(%s): target must be \"full\", \"mix\" or a fold id, got %s",
                   spec$id, paste(format(target), collapse = " ")))
    if (fold < 1L || fold > 1000L)
      stop(sprintf("seed_for(%s): fold %d outside 1:1000; seeds would collide across reps",
                   spec$id, fold))
    10000L + rep_id * 1000L + fold
  }
  block <- (.lb_str_hash(spec$id) %% 256L) * LB_SEED_CELL_BLOCK
  as.integer(LB_SEED_BASE + block + term)
}

## Offset of the balanced mixture fit inside a cell's seed block. The
## balanced mixture is a second fit of the same rep and must not share
## the seed of the standard one. The offset stays inside the block
## (width `LB_SEED_CELL_BLOCK`, largest other term about 1.01e6), so it
## collides with no other seed.
LB_SEED_MIX_BAL <- 1000000L

## Seed of a cell's mixture-IS fit: the `"mix"` seed for the standard
## mixture, that seed plus the offset for the balanced one.
##
## `adapter_base()$fit_mixture()` and the ISC generated-quantities pass
## of `mixis_int_la_isc` / `mixis_bal_int_la_isc` both read this
## function, so a pass and the fit whose draws it corrects cannot take
## different seeds.
#' @noRd
.lb_mixture_seed <- function(spec, rep_id, balanced = FALSE)
  as.integer(seed_for(spec, rep_id, "mix") +
               if (isTRUE(balanced)) LB_SEED_MIX_BAL else 0L)

## ── R-side proposal seeds ─────────────────────────────────────────────

## Width of one cell's block of proposal seeds, and the number of tries
## per stream. The two marginal bridges of `mlbridge_marg` need one seed
## per (rep, fold, stream, try); one stream and one try need 1e6 terms
## (rep 0..999 times fold 1..1000), so one cell needs
## `2 * LB_PROPOSAL_MAX_TRY` of them.
LB_PROPOSAL_CELL_BLOCK <- 8000000L
LB_PROPOSAL_MAX_TRY <- 4L

## The proposal streams: the bridge of the full marginal fit and the
## bridge of the fold marginal fit.
LB_PROPOSAL_STREAMS <- c("full", "fold")

## Deterministic seed of one R-side bridge proposal.
##
## The layout is separate from the MCMC layout of [seed_for()], because
## the terms of `seed_for()` leave no room for two streams of 1e6 terms:
##
## ```
## seed = LB_SEED_BASE (24877) + cell_block + slot * 1000000
##        + rep_id * 1000 + fold - 1
## cell_block = (djb2(cell id) %% 256) * 8000000
## slot       = (stream index - 1) * LB_PROPOSAL_MAX_TRY + (try - 1)
## ```
##
## The map is injective over `(rep_id, fold, stream, try)` inside a cell:
## `rep_id * 1000 + fold - 1` is in `0:999999` and each slot adds its own
## multiple of 1e6. It is injective across cells whose blocks differ: a
## cell term stays below the block width. Two cells with the same
## `djb2(cell id) %% 256` share their proposal seeds, as they share
## their MCMC seeds. The largest value is 2048024876, below
## `.Machine$integer.max`.
##
## A proposal seed can equal an MCMC seed of some cell, because the two
## layouts use different block widths. The bridge needs distinctness
## among the proposal seeds only: an MCMC seed goes to Stan's RNG and to
## the resampling of the Pathfinder inits, and those draw other variates
## than the proposal matrix.
##
## `rep_id`, `fold` and `att` are recycled to a common length.
#' @noRd
.lb_es_proposal_seed <- function(spec, rep_id, fold, stream, att = 1L) {
  spec <- resolve_model(spec)
  idx <- if (length(stream) == 1L) match(stream, LB_PROPOSAL_STREAMS) else NA_integer_
  if (is.na(idx))
    stop(sprintf(".lb_es_proposal_seed(%s): stream must be one of %s, got %s",
                 spec$id, paste(LB_PROPOSAL_STREAMS, collapse = ", "),
                 paste(format(stream), collapse = " ")))
  rep_id <- suppressWarnings(as.integer(rep_id))
  fold <- suppressWarnings(as.integer(fold))
  att <- suppressWarnings(as.integer(att))
  n <- max(length(rep_id), length(fold), length(att))
  if (!n || !length(rep_id) || !length(fold) || !length(att))
    stop(sprintf(".lb_es_proposal_seed(%s): rep_id, fold and att must not be empty",
                 spec$id))
  rep_id <- rep_len(rep_id, n)
  fold <- rep_len(fold, n)
  att <- rep_len(att, n)
  if (anyNA(rep_id) || any(rep_id < 0L | rep_id > 999L))
    stop(sprintf(".lb_es_proposal_seed(%s): rep_id must be in 0:999", spec$id))
  if (anyNA(fold) || any(fold < 1L | fold > 1000L))
    stop(sprintf(".lb_es_proposal_seed(%s): fold must be in 1:1000", spec$id))
  if (anyNA(att) || any(att < 1L | att > LB_PROPOSAL_MAX_TRY))
    stop(sprintf(".lb_es_proposal_seed(%s): att must be in 1:%d; the proposal seed layout has %d slots per stream",
                 spec$id, LB_PROPOSAL_MAX_TRY, LB_PROPOSAL_MAX_TRY))
  block <- as.numeric(.lb_str_hash(spec$id) %% 256L) *
    as.numeric(LB_PROPOSAL_CELL_BLOCK)
  slot <- (idx - 1L) * LB_PROPOSAL_MAX_TRY + (att - 1L)
  s <- LB_SEED_BASE + block + slot * 1e6 + rep_id * 1000 + fold - 1
  as.integer(s)
}

## ── Pathfinder inits ──────────────────────────────────────────────────

## Canonical Pathfinder configuration.
##
## Do not replace these numbers with other defaults. On
## pupil_sigma_group (4 reps x 3 configurations), `history_size = 5`
## (the CmdStan default when the argument is unset) puts the chains in a
## narrow minor mode. The chains then show high ESS, a clean rhat and no
## warning, and the result is 16-24 nat in error.
## `history_size = 50` and random inits both find the correct region.
##
## `psis_resample = FALSE` follows the birthdays.R recipe. With it,
## cmdstanr Pareto-smooths and resamples the paths itself when the
## Pathfinder object is passed as `init`. This gives distinct
## high-weight init draws, one per chain.
##
## @return CmdStanPathfinder, or NULL when the run failed or produced a
##   non-finite draw. On NULL, the caller falls back to Stan's random
##   inits and records the fallback.
#' @noRd
.lb_pathfinder_init <- function(model, standata, seed, chains,
                                sig_figs = NULL) {
  ## `sig_figs`: the CSV precision of the cell ([sampling_for()]). The
  ## draws of the Pathfinder CSV become the `$sample()` inits. At 8
  ## digits, the sum of squares of a `cholesky_factor_corr` row can miss
  ## 1 by more than the 1e-8 tolerance of `cholesky_corr_free`, and that
  ## chain does not start. NULL keeps the CmdStan default.
  args <- list(data = standata, seed = as.integer(seed + 77000000L),
               init = 0.1, num_paths = 10L, single_path_draws = 40L,
               draws = as.integer(chains), history_size = 50L,
               max_lbfgs_iters = 100L, psis_resample = FALSE,
               refresh = 0, show_messages = FALSE,
               show_exceptions = FALSE)
  if (!is.null(sig_figs)) args$sig_figs <- as.integer(sig_figs)
  pth <- tryCatch(do.call(model$pathfinder, args), error = function(e) {
    lb_log("Pathfinder failed (%s); the fit uses random inits", conditionMessage(e))
    NULL
  })
  if (is.null(pth)) return(NULL)
  d <- tryCatch(unclass(posterior::as_draws_matrix(pth$draws())),
                error = function(e) NULL)
  ## A Pathfinder run without an error but with a non-finite draw stops
  ## the sampler at init with an unclear message; treat it as a failure.
  if (is.null(d) || length(d) == 0L || !all(is.finite(d))) return(NULL)
  pth
}

## ── The one fit function ──────────────────────────────────────────────

## Evaluate `expr` with R's RNG seeded from `seed`, then restore the
## caller's RNG kind and state exactly (or remove `.Random.seed` if there
## was none). Base R only: `withr` is not a dependency. The code relies
## on lazy evaluation: R forces `expr` after `set.seed()`.
##
## The function also fixes the RNG kind. `set.seed(s)` gives a
## different stream under each RNG kind, and the kind depends on the
## process: a mirai daemon runs `L'Ecuyer-CMRG`, a plain `Rscript` runs
## Mersenne-Twister. Without a fixed kind, the same fit differs between
## a sweep and a standalone tool (sleep_group S=400 rep 1 fold 1: -52.94
## vs -52.37). `L'Ecuyer-CMRG` is the daemon kind, so a standalone tool
## reproduces the fits of a sweep.
LB_RNG_KIND <- c("L'Ecuyer-CMRG", "Inversion", "Rejection")

#' @noRd
.lb_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  old_kind <- RNGkind()
  on.exit({
    RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(as.integer(seed) %% .Machine$integer.max, kind = LB_RNG_KIND[1L],
           normal.kind = LB_RNG_KIND[2L], sample.kind = LB_RNG_KIND[3L])
  expr
}

## Reduce a per-chain diagnostic vector to one number, tolerating the
## NULL / empty / all-NA cases that `$diagnostic_summary()` returns for a
## fit whose chains partly failed.
#' @noRd
.lb_diag_reduce <- function(x, fun, empty = NA_real_) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(empty)
  fun(x)
}

## TRUE for the error of `posterior::resample_draws()` on a negative
## weight ("Assertion on 'weights' failed: Element 163 is not >= 0."),
## which `$sample()` raises while it turns Pathfinder draws into inits.
#' @noRd
.lb_is_init_weight_error <- function(e) {
  msg <- conditionMessage(e)
  grepl("Assertion on 'weights' failed", msg, fixed = TRUE) &&
    grepl("not >= 0", msg, fixed = TRUE)
}

## TRUE when a chain of a `$sample()` result ended with an error of its
## own: a positive return code, and no chain killed by a signal (a
## negative code, for example a memory kill, which a refit does not
## avoid). A fit object without `return_codes()` gives FALSE.
#' @noRd
.lb_chain_failed <- function(fit) {
  if (!is.function(fit$return_codes)) return(FALSE)
  rc <- fit$return_codes()
  length(rc) > 0L && !anyNA(rc) && any(rc > 0L) && !any(rc < 0L)
}

#' Fit one target with the package sampling protocol
#'
#' Every fit in the package goes through this function: the full fit, a
#' fold refit, the mixture-IS fit and an integrated generated-
#' quantities fit. It runs Pathfinder for the inits, then `$sample()`,
#' then packs the result into a [fit_bundle()].
#'
#' Init policy: with `init = "pathfinder"` the function runs the
#' canonical Pathfinder configuration (`num_paths = 10`,
#' `single_path_draws = 40`, `history_size = 50`,
#' `max_lbfgs_iters = 100`, `psis_resample = FALSE`, `init = 0.1`,
#' `draws = chains`, and the `sig_figs` of `sampling` when it is set, so
#' that the inits keep the precision that the cell needs). It falls back
#' to Stan's random inits in four cases:
#'
#' * Pathfinder raises an error;
#' * Pathfinder returns a non-finite draw;
#' * `$sample()` stops because cmdstanr's resampling of the Pathfinder
#'   draws got a negative Pareto-smoothed weight (posterior's
#'   `resample_draws()` assertion "Assertion on 'weights' failed ...
#'   not >= 0");
#' * a chain fails with the Pathfinder inits (a positive return code and
#'   no chain killed by a signal).
#'
#' In the last two cases the fit runs again with random inits and the
#' same seed. `diag$init_kind` records the init. The worker writes it to
#' the `fit_full_init_kind` / `fit_mix_init_kind` key columns for the
#' full and the mixture fit; a fold fit records it in its bundle and in
#' the log only.
#'
#' Errors from `$sample()` propagate to the caller, and the master's
#' task-level `tryCatch` reports them. A `NULL` return would make every
#' caller detect the failure again.
#'
#' @param model A `CmdStanModel`, usually from [compile_model()].
#' @param standata Stan data list, from the adapter's `standata()`.
#' @param sampling Sampler settings, normally [sampling_for()]`(spec, S)`:
#'   `chains`, `iter_sampling`, `iter_warmup`, `adapt_delta`,
#'   `max_treedepth`. Three optional entries are also read: `sig_figs`
#'   (CSV precision of the fit and of the Pathfinder run that makes the
#'   inits; `student_r2d2` needs 18, see its registry entry)
#'   and `threads` (mapped to `threads_per_chain`, and only usable with
#'   a model compiled with `stan_threads`). `extra`, a named list of
#'   other `$sample()` arguments, is passed on as it is. Missing entries
#'   fall back to [SAMPLING_DEFAULTS].
#' @param seed Integer seed, from [seed_for()].
#' @param init `"pathfinder"` (default) or `"random"`.
#' @param label Short string for the log line, e.g. `"sleep rep1 full"`.
#' @return A [fit_bundle()] with `log_lik = NULL` and a `meta` whose
#'   `cell`, `rep_id` and `target` are `NA`: the adapter fills both in,
#'   because this function has no information about cells.
#' @export
fit_one_target <- function(model, standata, sampling, seed,
                           init = c("pathfinder", "random"), label = "") {
  init <- match.arg(init)
  if (!inherits(model, "CmdStanModel"))
    stop(sprintf("fit_one_target(%s): model must be a CmdStanModel, got %s",
                 label, paste(class(model), collapse = "/")))
  sp <- utils::modifyList(SAMPLING_DEFAULTS, sampling %||% list())
  seed <- as.integer(seed)
  init_kind <- "random"
  init_arg <- NULL
  if (identical(init, "pathfinder")) {
    init_arg <- .lb_pathfinder_init(model, standata, seed, sp$chains,
                                    sig_figs = sp$sig_figs)
    if (!is.null(init_arg)) init_kind <- "pathfinder"
  }
  args <- list(data = standata, seed = seed, chains = as.integer(sp$chains),
               parallel_chains = as.integer(sp$chains),
               iter_warmup = as.integer(sp$iter_warmup),
               iter_sampling = as.integer(sp$iter_sampling),
               adapt_delta = sp$adapt_delta,
               max_treedepth = as.integer(sp$max_treedepth),
               refresh = 0, show_messages = FALSE)
  if (!is.null(sp$sig_figs)) args$sig_figs <- as.integer(sp$sig_figs)
  if (!is.null(sp$threads)) args$threads_per_chain <- as.integer(sp$threads)
  ## Other `$sample()` arguments of a sweep (`run_sweep(...)`).
  ## `.lb_sampler_patch()` refuses the ones that loobench sets itself.
  if (length(sp$extra)) args <- utils::modifyList(args, sp$extra)
  if (!is.null(init_arg)) args$init <- init_arg
  lb_log("fit %s: init=%s seed=%d chains=%d S=%d adapt_delta=%.2f",
         label, init_kind, seed, sp$chains, sp$chains * sp$iter_sampling,
         sp$adapt_delta)
  ## The R RNG is part of the fit. With a Pathfinder object as `init`,
  ## cmdstanr turns its draws into one init per chain by PSIS-resampling
  ## with R's global RNG (`process_init_approx()`). That state depends on
  ## all earlier work of the process. Without a seed, the same
  ## `(cell, rep, target)` gives different chains in a sweep daemon and
  ## in a new process (on phase2a: 0.6 to 3.2 nat of plain `brute` on
  ## every heavy-tailed fold).
  ## A seed for the R RNG from the CmdStan seed makes a fit depend only
  ## on its seed; `.lb_with_seed()` restores the caller's stream after.
  fit <- tryCatch(.lb_with_seed(seed, do.call(model$sample, args)),
                  error = function(e) e)
  ## cmdstanr turns the Pathfinder draws into chain inits by
  ## Pareto-smoothing the importance weights (`posterior::pareto_smooth()`)
  ## and resampling (`posterior::resample_draws()`). When most of the 400
  ## weights underflow to 0, the smoothed tail can hold weights of about
  ## -2e-16, and the resampling stops on its `weights >= 0` check. The
  ## seed is fixed, so a retry fails in the same way: refit with Stan's
  ## random inits, as when Pathfinder itself fails. Any other error
  ## propagates. A posterior that smooths the tail without an offset at a
  ## tied cutoff gives no smoothed weight below the cutoff, and then this
  ## fallback does not fire. It stays for a posterior that has the
  ## offset. A fit that used it records `init_kind = "random"`.
  if (inherits(fit, "error")) {
    if (is.null(args$init) || !.lb_is_init_weight_error(fit)) stop(fit)
    lb_log("fit %s: Pathfinder inits failed in cmdstanr's resampling (%s); refit with random inits",
           label, conditionMessage(fit))
    args$init <- NULL
    init_kind <- "random"
    fit <- .lb_with_seed(seed, do.call(model$sample, args))
  }
  ## A chain failed with the Pathfinder inits. Example: an init of a
  ## Cholesky factor of a correlation matrix whose rows CmdStan's
  ## `cholesky_corr_free` check rejects after the rounding of the
  ## Pathfinder CSV at fewer than 18 digits ("not a valid unit vector
  ## ... should be 1, but is 1"). The
  ## rounding is per init, so one to all chains can fail; the fit would
  ## keep fewer draws than S. The seed is fixed, so a retry fails in the
  ## same way: refit all chains with random inits, as above.
  if (!is.null(args$init) && .lb_chain_failed(fit)) {
    lb_log(paste0("fit %s: chain(s) failed with the Pathfinder inits (return codes %s); ",
                  "refit with random inits"),
           label, paste(fit$return_codes(), collapse = ","))
    args$init <- NULL
    init_kind <- "random"
    fit <- .lb_with_seed(seed, do.call(model$sample, args))
  }
  ds <- tryCatch(fit$diagnostic_summary(quiet = TRUE),
                 error = function(e) list())
  fit_diag <- list(
    init_kind = init_kind,
    n_divergent = .lb_diag_reduce(ds$num_divergent, sum, NA_real_),
    n_max_treedepth = .lb_diag_reduce(ds$num_max_treedepth, sum, NA_real_),
    min_ebfmi = .lb_diag_reduce(ds$ebfmi, min, NA_real_))
  draws <- posterior::as_draws_matrix(fit$draws())
  fit_bundle(fit = fit, model = model, standata = standata, draws = draws,
             log_lik = NULL, diag = fit_diag,
             meta = list(cell = NA_character_, rep_id = NA_integer_,
                         target = NA_character_,
                         S = posterior::ndraws(draws), seed = seed))
}

## ── Model cache ───────────────────────────────────────────────────────

## One compiled CmdStanModel per (stan file, include dir, cmdstan
## version) per process.
##
## The cache is in the package namespace. A `.GlobalEnv` cache does not
## stay between mirai tasks inside one daemon: mirai
## clears the global environment per task, and the daemon then does a
## full rebuild (188 s measured) on every rep. The namespace of a loaded
## package stays.
.lb_model_cache <- new.env(parent = emptyenv())

#' Cache key of one compiled model
#'
#' The key of [compile_model()]'s per-process cache: normalized Stan file
#' path, normalized include directory, and the CmdStan version (a CmdStan
#' upgrade must not reuse a binary built by the previous one). Exported
#' so that tests can check the cache without a compile.
#'
#' @param stan_file Path of the `.stan` file.
#' @param include_dir Optional extra `#include` directory.
#' @return A single string.
#' @export
#' @examples
#' model_cache_key(lb_path("stan", "exp3_linreg.stan"))
model_cache_key <- function(stan_file, include_dir = NULL) {
  norm <- function(p) tryCatch(normalizePath(p, mustWork = FALSE),
                               error = function(e) p)
  ver <- tryCatch(as.character(cmdstanr::cmdstan_version()),
                  error = function(e) "unknown")
  sprintf("%s|%s|cmdstan-%s", norm(stan_file),
          if (is.null(include_dir)) "" else norm(include_dir), ver)
}

#' Compile a Stan model, with a per-process cache
#'
#' Compiles `stan_file` and returns the `CmdStanModel`. A second call
#' with the same [model_cache_key()] returns the same object without
#' a call to the compiler. Thus one daemon can run many reps with one
#' compile.
#'
#' Two details are necessary:
#'
#' * the file is copied into a per-process temporary directory with
#'   [copy_stan_with_includes()], because `cmdstanr` resolves `#include`
#'   relative to the compiled file. A copy of the `.stan` file alone
#'   gives only "An error occured during compilation!".
#' * the model methods must work. `$log_prob()`, `$unconstrain_draws()`
#'   and `$constrain_variables()` need them, i.e. every bridge-sampling
#'   and moment-matching estimator. With cmdstanr < 1.0 the model is
#'   compiled with `compile_model_methods = TRUE` and
#'   `force_recompile = TRUE`. A model attached to a pre-existing
#'   executable has no in-session C++ code, and `$init_model_methods()`
#'   then fails with "Model methods cannot be used with a pre-compiled
#'   Stan executable". If each method catches this failure, every
#'   affected rep gets NA values without a warning. cmdstanr >= 1.0
#'   removes both arguments; the methods compile on first use, also on
#'   a reused executable. `.lb_compile_args()` picks the list.
#'
#' @param stan_file Path of the `.stan` file, usually from the
#'   adapter's `stan_source()`.
#' @param include_dir Optional directory passed to `cmdstanr` as
#'   `include_paths`, for includes that are not in the directory of
#'   `stan_file`.
#' @param cache Use (and fill) the per-process cache. `FALSE` compiles
#'   into a fresh directory and does not store the result.
#' @return A `CmdStanModel`.
#' @export
compile_model <- function(stan_file, include_dir = NULL, cache = TRUE) {
  if (!file.exists(stan_file))
    stop(sprintf("compile_model: Stan file not found: %s", stan_file))
  key <- model_cache_key(stan_file, include_dir)
  if (isTRUE(cache)) {
    hit <- get0(key, envir = .lb_model_cache, inherits = FALSE)
    if (!is.null(hit)) return(hit)
  }
  dest_dir <- if (isTRUE(cache))
    file.path(tempdir(), "loobench_stan", sprintf("m%07d", .lb_str_hash(key)))
  else
    tempfile("loobench_stan_")
  local_stan <- copy_stan_with_includes(stan_file, dest_dir)
  args <- .lb_compile_args(local_stan)
  if (!is.null(include_dir)) args$include_paths <- include_dir
  lb_log("compiling %s", basename(stan_file))
  mod <- do.call(cmdstanr::cmdstan_model, args)
  if (isTRUE(cache)) assign(key, mod, envir = .lb_model_cache)
  mod
}

## `cmdstan_model()` arguments for both cmdstanr generations. The test
## reads the signature and no version number, so a development build of
## either generation gets the right list. Only cmdstanr < 1.0 has a
## `compile` argument. Do not test for `compile_model_methods`: < 1.0
## passes it through `...`, so it is not in `formals()` there either.
## * cmdstanr < 1.0: `compile_model_methods = TRUE` plus
##   `force_recompile = TRUE`, see [compile_model()].
## * cmdstanr >= 1.0: both arguments are removed (`compile_model_methods`
##   is "unused argument"). `fit$log_prob()` and the other methods
##   compile themselves on first use, also on a reused executable, and
##   the build record decides when to rebuild.
#' @noRd
.lb_compile_args <- function(local_stan,
                             pre_v1 = "compile" %in%
                               names(formals(cmdstanr::cmdstan_model))) {
  if (isTRUE(pre_v1))
    list(local_stan, force_recompile = TRUE,
         compile_model_methods = TRUE, stanc_options = list("O1"))
  else
    list(local_stan, stanc_options = list("O1"))
}

## ── Fit bundle ────────────────────────────────────────────────────────

## Element names and the two validators, in one place: every estimator
## reads a bundle, so an incorrect name here affects 20 modules.
LB_BUNDLE_FIELDS <- c("fit", "model", "standata", "draws", "log_lik",
                      "diag", "meta")
LB_BUNDLE_DIAG_FIELDS <- c("init_kind", "n_divergent", "n_max_treedepth",
                           "min_ebfmi")
LB_BUNDLE_META_FIELDS <- c("cell", "rep_id", "target", "S", "seed")

#' Build a fit bundle
#'
#' The one object the estimators receive. Constructed by
#' [fit_one_target()] and completed by the adapter (`log_lik` and the
#' `meta` identity).
#'
#' @param fit The `CmdStanMCMC`, or `NULL` when only the draws are kept
#'   (an assembled or serialized bundle). Estimators that need
#'   `$log_prob()` must check for `NULL`.
#' @param model The `CmdStanModel` the fit came from.
#' @param standata The Stan data list the fit was run on. For a fold
#'   bundle this is the training data; `attr(standata, "lb_train_idx")`
#'   holds the training observation indices when the adapter subset the
#'   data by dropping rows.
#' @param draws A `posterior::draws_matrix` of every variable, chains
#'   merged.
#' @param log_lik `S x N_obs` numeric matrix, or `NULL` when the program
#'   has no `log_lik` generated quantity.
#' @param diag List with `init_kind` (`"pathfinder"` / `"random"`),
#'   `n_divergent`, `n_max_treedepth`, `min_ebfmi`.
#' @param meta List with `cell`, `rep_id`, `target` (`"full"`, `"mix"`
#'   or the fold id), `S` and `seed`.
#' @return A list of class `lb_bundle`.
#' @export
#' @examples
#' d <- posterior::as_draws_matrix(matrix(rnorm(20), 10, 2))
#' b <- fit_bundle(NULL, NULL, list(N = 2), d, NULL,
#'                 diag = list(init_kind = "random", n_divergent = 0,
#'                             n_max_treedepth = 0, min_ebfmi = 1.2),
#'                 meta = list(cell = "toy", rep_id = 1L, target = "full",
#'                             S = 10L, seed = 1L))
#' is_bundle(b)
fit_bundle <- function(fit, model, standata, draws, log_lik, diag, meta) {
  out <- list(fit = fit, model = model, standata = standata, draws = draws,
              log_lik = log_lik, diag = diag, meta = meta)
  class(out) <- "lb_bundle"
  out
}

#' Is this a fit bundle?
#'
#' @param x Any object.
#' @return `TRUE` or `FALSE`.
#' @export
#' @examples
#' is_bundle(list())
is_bundle <- function(x) inherits(x, "lb_bundle")

#' Check a fit bundle against its contract
#'
#' Fails with one message naming the first problem. Call it at the
#' boundary between the adapter and the estimators, not inside a per-fold
#' loop.
#'
#' @param x The object to check.
#' @return `invisible(TRUE)`; an invalid bundle raises.
#' @export
#' @examples
#' d <- posterior::as_draws_matrix(matrix(rnorm(20), 10, 2))
#' b <- fit_bundle(NULL, NULL, list(N = 2), d, NULL,
#'                 diag = list(init_kind = "random", n_divergent = 0,
#'                             n_max_treedepth = 0, min_ebfmi = 1.2),
#'                 meta = list(cell = "toy", rep_id = 1L, target = "full",
#'                             S = 10L, seed = 1L))
#' validate_bundle(b)
validate_bundle <- function(x) {
  if (!is_bundle(x))
    stop(sprintf("validate_bundle: not an lb_bundle, got %s",
                 paste(class(x), collapse = "/")))
  missing <- setdiff(LB_BUNDLE_FIELDS, names(x))
  if (length(missing) > 0)
    stop(sprintf("validate_bundle: missing element(s) %s",
                 paste(missing, collapse = ", ")))
  if (!inherits(x$draws, "draws_matrix"))
    stop(sprintf("validate_bundle: draws must be a posterior draws_matrix, got %s",
                 paste(class(x$draws), collapse = "/")))
  S <- posterior::ndraws(x$draws)
  if (!is.null(x$log_lik)) {
    if (!is.matrix(x$log_lik) || !is.numeric(x$log_lik))
      stop("validate_bundle: log_lik must be a numeric matrix or NULL")
    if (nrow(x$log_lik) != S)
      stop(sprintf("validate_bundle: log_lik has %d rows, draws have %d",
                   nrow(x$log_lik), S))
  }
  d_missing <- setdiff(LB_BUNDLE_DIAG_FIELDS, names(x$diag %||% list()))
  if (length(d_missing) > 0)
    stop(sprintf("validate_bundle: diag is missing %s",
                 paste(d_missing, collapse = ", ")))
  if (!x$diag$init_kind %in% c("pathfinder", "random"))
    stop(sprintf("validate_bundle: diag$init_kind must be pathfinder or random, got %s",
                 format(x$diag$init_kind)))
  m_missing <- setdiff(LB_BUNDLE_META_FIELDS, names(x$meta %||% list()))
  if (length(m_missing) > 0)
    stop(sprintf("validate_bundle: meta is missing %s",
                 paste(m_missing, collapse = ", ")))
  invisible(TRUE)
}
