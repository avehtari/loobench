## test-fit.R --- seeds, the model cache key, the fit bundle.
##
## Nothing here fits a model. The sampling path needs CmdStan and takes
## minutes; the `--test` smoke test on the cluster covers it.
## The tests here check the local
## decisions around the fit: the seed family, the cache key and the
## bundle contract.
##
## The seed base offset and the bundle element names are written out
## literally here. A test that reads the constant it checks cannot fail.

SEED_BASE <- 24877L
BUNDLE_FIELDS <- c("fit", "model", "standata", "draws", "log_lik",
                   "diag", "meta")

## A cell the registry does not know, to prove nothing reads the
## registry beyond `resolve_model()`.
toy_spec <- model_entry(
  id = "toy_seed", class = "stan", fold_kind = "loo", family = "gaussian",
  data = "extdata/toy.rds", stan = "stan/toy.stan")

synthetic_bundle <- function(S = 10L, n = 3L) {
  draws <- posterior::as_draws_matrix(matrix(rnorm(S * 2), S, 2))
  fit_bundle(fit = NULL, model = NULL, standata = list(N = n), draws = draws,
             log_lik = matrix(seq_len(S * n), S, n),
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.1),
             meta = list(cell = "toy_seed", rep_id = 1L, target = "full",
                         S = S, seed = 1L))
}

## ── seed_for ──────────────────────────────────────────────────────────

test_that(".lb_with_seed makes the RNG a function of the seed and restores the caller", {
  ## cmdstanr resamples Pathfinder draws into chain inits with R's global
  ## RNG; without the wrapper a fit depends on the process history.
  a <- .lb_with_seed(123L, stats::runif(5))
  set.seed(999); invisible(stats::runif(100))          # a different history
  b <- .lb_with_seed(123L, stats::runif(5))
  expect_identical(a, b)
  ## The caller's stream continues as if the call had not happened.
  set.seed(7); x1 <- stats::runif(3); y1 <- stats::runif(3)
  set.seed(7); x2 <- stats::runif(3)
  invisible(.lb_with_seed(42L, stats::runif(1000)))
  y2 <- stats::runif(3)
  expect_identical(x1, x2)
  expect_identical(y1, y2)
  ## No `.Random.seed` before -> none after.
  if (exists(".Random.seed", envir = globalenv()))
    rm(".Random.seed", envir = globalenv())
  invisible(.lb_with_seed(1L, stats::runif(1)))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  ## A large seed from seed_for() works.
  expect_length(.lb_with_seed(seed_for("sleep", 1L, 144L), stats::runif(2)), 2L)
})

test_that(".lb_with_seed ignores the caller's RNG kind and restores it", {
  ## A mirai daemon runs L'Ecuyer-CMRG and a plain Rscript runs
  ## Mersenne-Twister; without the wrapper the same seeded fit differs.
  old <- RNGkind()
  on.exit(RNGkind(old[1L], old[2L], old[3L]), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(1)
  a <- .lb_with_seed(123L, stats::runif(5))
  expect_identical(RNGkind()[1L], "Mersenne-Twister")
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(1)
  b <- .lb_with_seed(123L, stats::runif(5))
  expect_identical(RNGkind()[1L], "L'Ecuyer-CMRG")
  expect_identical(a, b)
  ## The caller's stream continues unchanged under its own kind.
  set.seed(9); x1 <- stats::runif(3); y1 <- stats::runif(3)
  set.seed(9); x2 <- stats::runif(3)
  invisible(.lb_with_seed(5L, stats::rnorm(50)))
  y2 <- stats::runif(3)
  expect_identical(c(x1, y1), c(x2, y2))
})

test_that("seed_for is deterministic and integer", {
  s <- seed_for("sleep", 3, "full")
  expect_identical(s, seed_for("sleep", 3, "full"))
  expect_identical(s, seed_for(resolve_model("sleep"), 3L, "full"))
  expect_true(is.integer(s))
  expect_true(s >= 1L && s <= .Machine$integer.max)
})

test_that("seed_for is 24877 + cell block + target term", {
  ## Per cell the seed is `24877 + cell_block + target_term`, and the
  ## target terms are: `rep_id`, `2000000 + rep_id` and
  ## `10000 + rep_id * 1000 + fold`.
  block <- seed_for(toy_spec, 0, "full") - SEED_BASE
  expect_true(block >= 0L)
  expect_equal(seed_for(toy_spec, 7, "full"),
               SEED_BASE + block + 7L)
  expect_equal(seed_for(toy_spec, 7, 12),
               SEED_BASE + block + 10000L + 7000L + 12L)
  expect_equal(seed_for(toy_spec, 7, "mix"),
               SEED_BASE + block + 2000000L + 7L)
})

test_that("seed_for differs across rep, target and cell", {
  reps <- vapply(0:20, function(r) seed_for("sleep", r, "full"), integer(1))
  expect_equal(anyDuplicated(reps), 0L)
  folds <- vapply(1:50, function(f) seed_for("sleep", 3, f), integer(1))
  expect_equal(anyDuplicated(folds), 0L)
  ## Targets never share a seed inside one (cell, rep).
  three <- c(seed_for("sleep", 3, "full"), seed_for("sleep", 3, "mix"),
             seed_for("sleep", 3, 1))
  expect_equal(anyDuplicated(three), 0L)
  ## Two cells do not fit the same rep with the same seed.
  expect_false(seed_for("sleep", 3, "full") == seed_for("phase3", 3, "full"))
})

test_that("every registry cell gives an in-range seed", {
  s <- vapply(registry_ids(), function(i) seed_for(i, 100, 1), integer(1))
  expect_true(all(is.finite(s)))
  expect_true(all(s >= 1L))
  expect_true(all(s <= .Machine$integer.max))
})

test_that("no two registry cells share a seed block", {
  ## The block is `(djb2(id) %% 256) * 4000000`. Two cells with the same
  ## block share every seed, at every rep, target and fold, so their
  ## reps are not independent.
  ids <- registry_ids()
  blocks <- vapply(ids, function(i) seed_for(i, 0, "full") - SEED_BASE,
                   integer(1))
  expect_identical(unname(ids[duplicated(blocks)]), character(0))
  ## Each block is a multiple of the block width.
  expect_true(all(blocks %% 4000000L == 0L))
})

test_that("proposal seeds are distinct over rep, fold, stream and try", {
  ## The proposal seeds of the marginal bridges seed R's RNG. Two
  ## bridges with one seed draw the same proposal matrix, so the layout
  ## must be injective over (rep, fold, stream, try) inside a cell.
  id <- "pupil_group"
  reps <- rep(0:999, each = 1000L)
  folds <- rep(1:1000, times = 1000L)
  seeds <- unlist(lapply(c("full", "fold"), function(st)
    lapply(seq_len(LB_PROPOSAL_MAX_TRY), function(a)
      .lb_es_proposal_seed(id, reps, folds, st, a))), use.names = FALSE)
  expect_length(seeds, 2L * LB_PROPOSAL_MAX_TRY * 1000000L)
  expect_true(is.integer(seeds))
  expect_true(all(seeds >= 1L & seeds <= .Machine$integer.max))
  expect_equal(anyDuplicated(seeds), 0L)
  ## The two streams of one fold differ, and so do two cells.
  expect_false(.lb_es_proposal_seed(id, 3L, 4L, "full") ==
                 .lb_es_proposal_seed(id, 3L, 4L, "fold"))
  expect_false(.lb_es_proposal_seed(id, 3L, 4L, "full") ==
                 .lb_es_proposal_seed("sleep", 3L, 4L, "full"))
  ## The bounds of the layout are checked, not assumed.
  expect_error(.lb_es_proposal_seed(id, 1000L, 1L, "full"), "rep_id")
  expect_error(.lb_es_proposal_seed(id, 1L, 1001L, "full"), "fold")
  expect_error(.lb_es_proposal_seed(id, 1L, 0L, "full"), "fold")
  expect_error(.lb_es_proposal_seed(id, 1L, 1L, "mix"), "stream")
  expect_error(.lb_es_proposal_seed(id, 1L, 1L, "full",
                                    LB_PROPOSAL_MAX_TRY + 1L), "att")
})

test_that("seed_for refuses inputs that would collide", {
  expect_error(seed_for("sleep", 1000, "full"), "rep_id must be in 0:999")
  expect_error(seed_for("sleep", -1, "full"), "rep_id must be in 0:999")
  expect_error(seed_for("sleep", 1, 1001), "outside 1:1000")
  expect_error(seed_for("sleep", 1, 0), "outside 1:1000")
  expect_error(seed_for("sleep", 1, "middle"), "full")
})

## ── Model cache key ───────────────────────────────────────────────────

test_that("model_cache_key separates files, include dirs and versions", {
  a <- lb_path("stan", "exp3_linreg.stan")
  b <- lb_path("stan", "exp2_paananen.stan")
  expect_identical(model_cache_key(a), model_cache_key(a))
  expect_false(model_cache_key(a) == model_cache_key(b))
  expect_false(model_cache_key(a) == model_cache_key(a, include_dir = "."))
  ## Same file through a different spelling of the same path is one key:
  ## the daemon must not compile `inst/stan/x.stan` twice.
  expect_identical(model_cache_key(a),
                   model_cache_key(file.path(dirname(a), ".", basename(a))))
  expect_true(grepl("cmdstan-", model_cache_key(a), fixed = TRUE))
})

test_that("compile args fit both cmdstanr generations", {
  old <- .lb_compile_args("m.stan", pre_v1 = TRUE)
  expect_true(isTRUE(old$compile_model_methods) && isTRUE(old$force_recompile))
  new <- .lb_compile_args("m.stan", pre_v1 = FALSE)
  expect_null(new$compile_model_methods)
  expect_null(new$force_recompile)
  expect_identical(new$stanc_options, list("O1"))
  ## The installed generation: < 1.0 (has `compile` and `...`) must get
  ## the methods; >= 1.0 (no `...`) must get only its own argument names,
  ## else "unused argument".
  fm <- names(formals(cmdstanr::cmdstan_model))
  got <- .lb_compile_args("m.stan")
  if ("compile" %in% fm) {
    expect_true(isTRUE(got$compile_model_methods))
  } else {
    expect_false("..." %in% fm)
    expect_true(all(setdiff(names(got), "") %in% fm))
  }
})

test_that("compile_model fails loudly on a missing file", {
  expect_error(compile_model(file.path(tempdir(), "no_such_model.stan")),
               "Stan file not found")
})

## ── Fit bundle ────────────────────────────────────────────────────────

test_that("fit_bundle round-trips its elements", {
  b <- synthetic_bundle()
  expect_true(is_bundle(b))
  expect_false(is_bundle(list()))
  expect_identical(names(b), BUNDLE_FIELDS)
  expect_null(b$fit)
  expect_equal(dim(b$log_lik), c(10L, 3L))
  expect_equal(posterior::ndraws(b$draws), 10L)
  expect_equal(b$meta$target, "full")
  expect_true(validate_bundle(b))
})

test_that("validate_bundle names what is wrong", {
  b <- synthetic_bundle()
  expect_error(validate_bundle(list(a = 1)), "not an lb_bundle")

  no_draws <- b
  no_draws$draws <- matrix(0, 10, 2)
  expect_error(validate_bundle(no_draws), "draws_matrix")

  short_ll <- b
  short_ll$log_lik <- matrix(0, 4, 3)
  expect_error(validate_bundle(short_ll), "log_lik has 4 rows")

  bad_init <- b
  bad_init$diag$init_kind <- "laplace"
  expect_error(validate_bundle(bad_init), "pathfinder or random")

  no_diag <- b
  no_diag$diag$min_ebfmi <- NULL
  expect_error(validate_bundle(no_diag), "diag is missing min_ebfmi")

  no_meta <- b
  no_meta$meta$seed <- NULL
  expect_error(validate_bundle(no_meta), "meta is missing seed")

  dropped <- b
  dropped$model <- NULL
  expect_error(validate_bundle(dropped), "missing element")
})

test_that("a NULL log_lik is a valid bundle, but a deleted one is not", {
  b <- synthetic_bundle()
  ## The contract keeps the element and sets it to NULL. `$<- NULL`
  ## deletes it instead, which is the mistake validate_bundle catches:
  ## a bundle with six elements is a truncated bundle.
  b["log_lik"] <- list(NULL)
  expect_length(b, 7L)
  expect_null(b$log_lik)
  expect_true(validate_bundle(b))

  deleted <- synthetic_bundle()
  deleted$log_lik <- NULL
  expect_error(validate_bundle(deleted), "missing element\\(s\\) log_lik")
})

## ── Init fallback ─────────────────────────────────────────────────────

## A fake model whose `$sample()` records its argument names and fails
## with posterior's negative-weight assertion whenever it gets `init`.
weight_fail_model <- function(calls) {
  m <- new.env()
  m$sample <- function(...) {
    a <- list(...)
    calls$names[[length(calls$names) + 1L]] <- names(a)
    if (!is.null(a$init))
      stop("Assertion on 'weights' failed: Element 163 is not >= 0.")
    f <- new.env()
    f$diagnostic_summary <- function(...)
      list(num_divergent = c(0, 0), num_max_treedepth = c(0, 0), ebfmi = c(1, 1.1))
    f$draws <- function(...)
      posterior::as_draws_matrix(matrix(as.numeric(1:8), 4, 2,
                                        dimnames = list(NULL, c("a", "b"))))
    f
  }
  class(m) <- "CmdStanModel"
  m
}

test_that("a negative Pathfinder-init weight falls back to random inits", {
  ## cmdstanr's resampling of the Pathfinder draws can stop on a
  ## Pareto-smoothed weight of about -2e-16; the seed is fixed, so only
  ## a refit without the Pathfinder init avoids it.
  testthat::local_mocked_bindings(.lb_pathfinder_init = function(...) list(pf = TRUE))
  calls <- new.env(); calls$names <- list()
  m <- weight_fail_model(calls)
  out <- capture.output(b <- fit_one_target(m, list(), sampling_for("sleep", 400L),
                                            seed = 1L, label = "toy"))
  expect_length(calls$names, 2L)
  expect_true("init" %in% calls$names[[1L]])
  expect_false("init" %in% calls$names[[2L]])
  expect_identical(b$diag$init_kind, "random")
  expect_true(any(grepl("refit with random inits", out, fixed = TRUE)))
  expect_true(validate_bundle(b))
})

## A fake model whose `$sample()` records the seed and the init of each
## call and returns a fit with the given return codes: `rc_init` with
## Pathfinder inits, all zero without.
rc_model <- function(calls, rc_init) {
  m <- new.env()
  m$sample <- function(...) {
    a <- list(...)
    calls$seed <- c(calls$seed, a$seed)
    calls$init <- c(calls$init, !is.null(a$init))
    rc <- if (!is.null(a$init)) rc_init else rep(0L, length(rc_init))
    f <- new.env()
    f$return_codes <- function() rc
    f$diagnostic_summary <- function(...)
      list(num_divergent = c(0, 0), num_max_treedepth = c(0, 0), ebfmi = c(1, 1.1))
    f$draws <- function(...) {
      if (all(rc != 0L)) stop("No chains finished successfully.")
      posterior::as_draws_matrix(matrix(as.numeric(1:8), 4, 2,
                                        dimnames = list(NULL, c("a", "b"))))
    }
    f
  }
  class(m) <- "CmdStanModel"
  m
}

test_that("a chain that fails with Pathfinder inits gives a refit with random inits", {
  testthat::local_mocked_bindings(.lb_pathfinder_init = function(...) list(pf = TRUE))
  fit <- function(rc_init, init = "pathfinder") {
    calls <- new.env()
    m <- rc_model(calls, rc_init)
    out <- capture.output(b <- fit_one_target(m, list(), sampling_for("sleep", 400L),
                                              seed = 7L, init = init, label = "toy"))
    list(b = b, calls = calls, out = out)
  }
  ## Every chain fails at init, and one chain only: one refit with
  ## random inits and the same seed.
  for (rc in list(c(1L, 1L, 1L, 1L), c(0L, 1L, 0L, 0L))) {
    r <- fit(rc)
    expect_identical(r$calls$init, c(TRUE, FALSE))
    expect_identical(r$calls$seed, c(7L, 7L))
    expect_identical(r$b$diag$init_kind, "random")
    expect_true(any(grepl("refit with random inits", r$out, fixed = TRUE)))
  }
  ## All chains finish: one call, the Pathfinder fit is kept.
  r <- fit(c(0L, 0L, 0L, 0L))
  expect_identical(r$calls$init, TRUE)
  expect_identical(r$b$diag$init_kind, "pathfinder")
  ## A chain killed by a signal is not refit.
  f <- new.env(); f$return_codes <- function() c(0L, -9L, 0L, 0L)
  expect_false(.lb_chain_failed(f))
  expect_false(.lb_chain_failed(new.env()))
  ## Random inits from the start: no refit, the error of `draws()` stays.
  calls <- new.env()
  m <- rc_model(calls, c(1L, 1L, 1L, 1L))
  m$sample <- function(...) {
    calls$init <- c(calls$init, !is.null(list(...)$init))
    f <- new.env()
    f$return_codes <- function() c(1L, 1L, 1L, 1L)
    f$diagnostic_summary <- function(...) list()
    f$draws <- function(...) stop("No chains finished successfully.")
    f
  }
  expect_error(capture.output(fit_one_target(m, list(), sampling_for("sleep", 400L),
                                             seed = 7L, init = "random")),
               "No chains finished")
  expect_identical(calls$init, FALSE)
})

test_that("Pathfinder writes its draws with the precision of the cell", {
  ## A cell with a `cholesky_factor_corr` parameter has `sig_figs = 18`;
  ## its Pathfinder draws are inits and need the same precision.
  ## The argument reaches `$pathfinder()`, and NULL passes none.
  seen <- new.env()
  m <- new.env()
  m$pathfinder <- function(...) {
    seen$args <- list(...)
    stop("stop after the call")
  }
  capture.output(expect_null(.lb_pathfinder_init(m, list(), 1L, 4L, sig_figs = 18L)))
  expect_identical(seen$args$sig_figs, 18L)
  capture.output(expect_null(.lb_pathfinder_init(m, list(), 1L, 4L)))
  expect_false("sig_figs" %in% names(seen$args))
  ## `fit_one_target()` passes the precision of `sampling`.
  got <- new.env()
  testthat::local_mocked_bindings(.lb_pathfinder_init = function(model, standata, seed,
                                                                 chains, sig_figs = NULL) {
    got$sf <- c(got$sf, if (is.null(sig_figs)) NA_integer_ else sig_figs)
    NULL
  })
  calls <- new.env()
  for (cl in c("sleep_group", "nabiximols"))
    capture.output(fit_one_target(rc_model(calls, c(0L, 0L, 0L, 0L)), list(),
                                  sampling_for(cl, 400L), seed = 1L))
  expect_identical(got$sf, c(18L, NA_integer_))
})

test_that("other $sample() errors propagate without a refit", {
  testthat::local_mocked_bindings(.lb_pathfinder_init = function(...) list(pf = TRUE))
  n <- 0L
  m <- new.env()
  m$sample <- function(...) { n <<- n + 1L; stop("chain 1 failed") }
  class(m) <- "CmdStanModel"
  expect_error(capture.output(fit_one_target(m, list(), sampling_for("sleep", 400L),
                                             seed = 1L)),
               "chain 1 failed")
  expect_identical(n, 1L)
  ## The weight error without a Pathfinder init (init = "random") is not
  ## retried either: no fallback exists.
  calls <- new.env(); calls$names <- list()
  m2 <- weight_fail_model(calls)
  m2$sample <- function(...) {
    calls$names[[length(calls$names) + 1L]] <- names(list(...))
    stop("Assertion on 'weights' failed: Element 1 is not >= 0.")
  }
  expect_error(capture.output(fit_one_target(m2, list(), sampling_for("sleep", 400L),
                                             seed = 1L, init = "random")),
               "Assertion on 'weights'")
  expect_length(calls$names, 1L)
  expect_false(.lb_is_init_weight_error(simpleError("Assertion on 'x' failed")))
})
