## test-adapter-stan.R --- the seven `stan` cells, without fitting.
##
## `standata()` is the whole of `adapter_stan`. Its fold rule zeroes the
## weight of each held-out observation. It runs on the real shipped data
## here: the rule reads the data, so a synthetic list would test the
## wrong thing.

stan_cells <- cells_of_class("stan")
ad <- adapter_stan()

## `weights_cells` are the five posteriordb-origin cells; `drop_cells`
## are the two Paananen replications. All seven data files carry a
## `weights` vector, and all seven take the same fold rule.
weights_cells <- c("Mh_data-Mh_model", "Mtbh_data-Mtbh_model",
                   "Mth_data-Mth_model", "lsat_data-lsat_model",
                   "mcycle_gp-accel_gp")
drop_cells <- c("phase2a", "phase3")

test_that("the registry has exactly the seven expected stan cells", {
  expect_setequal(stan_cells, c(weights_cells, drop_cells))
  expect_length(stan_cells, 7L)
})

## ── load_data / n_obs ─────────────────────────────────────────────────

test_that("every stan cell loads, and n_obs agrees with n_folds", {
  for (id in stan_cells) {
    spec <- resolve_model(id)
    d <- ad$load_data(spec)
    expect_true(is.list(d), info = id)
    expect_false(is.data.frame(d), info = id)
    ## `folds.R` defines the fold count; the adapter must give the same
    ## count, or fold ids no longer identify observations.
    expect_identical(as.integer(ad$n_obs(spec, d)),
                     as.integer(n_folds(spec, d)), info = id)
    expect_true(ad$n_obs(spec, d) > 1L, info = id)
  }
})

test_that("n_obs prefers weights over N, and says so when both are absent", {
  spec <- resolve_model("phase3")
  expect_equal(ad$n_obs(spec, list(weights = rep(1, 12), N = 99L)), 12L)
  expect_equal(ad$n_obs(spec, list(N = 7L)), 7L)
  expect_error(ad$n_obs(spec, list(y = 1:3)), "neither \\$weights nor \\$N")
  expect_error(ad$n_obs(spec, data.frame(y = 1:3)), "Stan data list")
})

test_that("EVERY stan cell carries weights, so there is one fold rule", {
  ## `phase2a` and `phase3` must not differ from the
  ## other cells. Their programs declare `vector<lower=0>[N] weights` and
  ## `tools/build_extdata.R` writes the vector into the data file, so no
  ## cell drops rows.
  ## A cell without `weights` is a defect.
  for (id in stan_cells) {
    d <- ad$load_data(resolve_model(id))
    expect_false(is.null(d$weights), info = id)
    expect_length(d$weights, ad$n_obs(resolve_model(id), d))
    expect_true(all(d$weights == 1), info = id)
  }
  ## The Stan programs declare it.
  for (id in stan_cells) {
    src <- readLines(ad$stan_source(resolve_model(id)), warn = FALSE)
    expect_true(any(grepl("vector<lower=0>\\[N\\]\\s+weights|vector<lower=0>\\[M\\]\\s+weights",
                          src)), info = id)
    expect_true(any(grepl("dot_product\\(weights", src)), info = id)
  }
})

test_that("standata refuses a Stan data list without weights", {
  spec <- resolve_model("phase3")
  d <- ad$load_data(spec)
  bare <- d[setdiff(names(d), "weights")]
  ## The full-data call needs no weights column to pass through ...
  expect_silent(invisible(ad$standata(spec, bare, train_idx = NULL)))
  ## ... but a fold does, and the error names the fix.
  expect_error(ad$standata(spec, bare, train_idx = seq_len(d$N - 1L)),
               "has no `weights`")
  expect_error(ad$standata(spec, bare, train_idx = seq_len(d$N - 1L)),
               "add it to the cell data file")
})

## ── standata: the full data ───────────────────────────────────────────

test_that("standata passes the full data through and sets mixis = 0", {
  for (id in stan_cells) {
    spec <- resolve_model(id)
    d <- ad$load_data(spec)
    sd <- ad$standata(spec, d, train_idx = NULL)
    ## `mixis` is declared by all seven base programs; two data files
    ## do not carry it, so the adapter adds it.
    expect_identical(sd$mixis, 0L, info = id)
    expect_equal(attr(sd, "lb_train_idx"), seq_len(ad$n_obs(spec, d)),
                 info = id)
    ## Nothing else changes.
    keep <- setdiff(names(d), "mixis")
    expect_equal(sd[keep], d[keep], info = id)
  }
})

## ── standata: a training subset ───────────────────────────────────────

test_that("the weights rule zeroes the held-out weight and keeps N", {
  for (id in weights_cells) {
    spec <- resolve_model(id)
    d <- ad$load_data(spec)
    n <- ad$n_obs(spec, d)
    sd <- ad$standata(spec, d, train_idx = seq_len(n - 1L))
    expect_length(sd$weights, n)
    expect_equal(sd$weights, c(rep(1, n - 1L), 0), info = id)
    expect_equal(sum(sd$weights), n - 1, info = id)
    ## Every other element is untouched: same N, same y, same design.
    keep <- setdiff(names(d), c("weights", "mixis"))
    expect_equal(sd[keep], d[keep], info = id)
    expect_equal(attr(sd, "lb_train_idx"), seq_len(n - 1L), info = id)
  }
})

test_that("the weights rule holds out a middle observation too", {
  spec <- resolve_model("Mh_data-Mh_model")
  d <- ad$load_data(spec)
  n <- ad$n_obs(spec, d)
  sd <- ad$standata(spec, d, train_idx = setdiff(seq_len(n), 5L))
  expect_equal(sd$weights[5], 0)
  expect_equal(sum(sd$weights), n - 1)
  expect_identical(sd$M, d$M)
})

test_that("the Paananen cells take the weights rule, like the others", {
  ## The data is not subset: N, y, x and the offset are
  ## untouched and only the weight changes. That is what lets
  ## `est_brute()` read the held-out score out of the fold refit
  ## (its column-order guard in `R/est_bridge.R` cannot fire).
  for (id in c("phase2a", "phase3")) {
    spec <- resolve_model(id)
    d <- ad$load_data(spec)
    n <- ad$n_obs(spec, d)
    sd <- ad$standata(spec, d, train_idx = setdiff(seq_len(n), 3L))
    expect_equal(sd$N, n, info = id)                 # N does not shrink
    expect_equal(nrow(sd$x), n, info = id)
    expect_length(sd$y, n)
    expect_equal(sd$y, d$y, info = id)
    expect_equal(sd$x, d$x, info = id)
    expect_equal(sd$weights, as.numeric(seq_len(n) != 3L), info = id)
    expect_equal(sum(sd$weights), n - 1, info = id)
    expect_identical(sd$K, d$K, info = id)
    expect_identical(sd$beta_prior_scale, d$beta_prior_scale, info = id)
    expect_equal(attr(sd, "lb_train_idx"), setdiff(seq_len(n), 3L), info = id)
  }
  ## phase2a's offset vector is per-observation and stays whole.
  spec <- resolve_model("phase2a")
  d <- ad$load_data(spec)
  sd <- ad$standata(spec, d, train_idx = setdiff(seq_len(d$N), 3L))
  expect_length(sd$log_offset, d$N)
  expect_equal(sd$log_offset, d$log_offset)
})

test_that("standata rejects an impossible training set", {
  spec <- resolve_model("phase3")
  d <- ad$load_data(spec)
  n <- ad$n_obs(spec, d)
  expect_error(ad$standata(spec, d, train_idx = integer(0)), "empty")
  expect_error(ad$standata(spec, d, train_idx = c(1L, n + 1L)),
               "outside 1:")
  expect_error(ad$standata(spec, d, train_idx = c(0L, 1L)), "outside 1:")
  expect_error(ad$standata(spec, data.frame(y = 1:3)), "Stan data list")
})

test_that("standata rejects an NA in train_idx", {
  ## An NA index names no observation. `sort()` drops it, so the check
  ## must run before the sort; else `c(1, NA)` trains on observation 1
  ## alone and holds out every other row.
  spec <- resolve_model("phase3")
  d <- ad$load_data(spec)
  n <- ad$n_obs(spec, d)
  expect_error(ad$standata(spec, d, train_idx = c(1L, NA)),
               "train_idx has NA")
  expect_error(ad$standata(spec, d, train_idx = c(NA_real_, 2, 3)),
               "train_idx has NA")
  ## A value that is not a number becomes NA in the conversion.
  expect_error(ad$standata(spec, d, train_idx = c("1", "a")),
               "train_idx has NA")
  ## A valid training set still passes.
  expect_silent(invisible(ad$standata(spec, d, train_idx = seq_len(n - 1L))))
})

## ── stan_source ───────────────────────────────────────────────────────

test_that("every stan cell has its base Stan file on disk", {
  for (id in stan_cells) {
    spec <- resolve_model(id)
    p <- ad$stan_source(spec)
    expect_true(file.exists(p), info = id)
    expect_identical(basename(p), basename(spec$stan), info = id)
    ## The estimators read `log_lik` from the generated quantities of
    ## this file.
    expect_true(any(grepl("log_lik", readLines(p, warn = FALSE))), info = id)
  }
})

test_that("an undeclared Stan role fails with the declared ones listed", {
  expect_error(ad$stan_source(resolve_model("phase3"), "mixis"),
               "no Stan source for role")
  expect_error(ad$stan_source(resolve_model("Mh_data-Mh_model"), "isc"),
               "no Stan source for role")
})

## ── log_lik_fold ──────────────────────────────────────────────────────

test_that("log_lik_fold sums the columns of one fold", {
  S <- 8L
  n <- 5L
  ll <- matrix(seq_len(S * n), S, n)
  b <- fit_bundle(NULL, NULL, list(N = n),
                  posterior::as_draws_matrix(matrix(rnorm(S * 2), S, 2)),
                  ll,
                  diag = list(init_kind = "pathfinder", n_divergent = 0,
                              n_max_treedepth = 0, min_ebfmi = 1.3),
                  meta = list(cell = "toy", rep_id = 1L, target = 2L,
                              S = S, seed = 1L))
  ## One observation (LOO): the column itself.
  expect_equal(ad$log_lik_fold(b, 2L), ll[, 2])
  ## Several observations (LOGO): their sum.
  expect_equal(ad$log_lik_fold(b, c(1L, 4L)), ll[, 1] + ll[, 4])
  expect_length(ad$log_lik_fold(b, c(1L, 4L)), S)
  expect_error(ad$log_lik_fold(b, integer(0)), "empty")
  expect_error(ad$log_lik_fold(b, n + 1L), "outside 1:5")
  b$log_lik <- NULL
  expect_error(ad$log_lik_fold(b, 1L), "no log_lik")
})

## ── log_lik_upars ─────────────────────────────────────────────────────

## A bundle that carries only what `stan_log_lik_upars()` reads before
## it returns its closure: no CmdStan runs here.
upars_bundle <- function()
  list(fit = list(), standata = list(N = 3L), meta = list(seed = 1L),
       model = list(variables = function() list(parameters = list(mu = 1))))

test_that("stan log_lik_upars refuses an empty obs_idx", {
  ## `max(integer(0))` is -Inf, so the column check of the closure
  ## passes and the result is a vector of zeros, which reads as a fold
  ## log-likelihood of 0.
  expect_error(stan_log_lik_upars(upars_bundle(), integer(0)),
               "obs_idx is empty")
  ## A fold with observations builds the closure.
  expect_true(is.function(stan_log_lik_upars(upars_bundle(), c(1L, 2L))))
})

## ── Dispatch ──────────────────────────────────────────────────────────

test_that("adapter_for resolves the stan class and refuses inventions", {
  expect_true(is.function(adapter_for("stan")$standata))
  expect_error(adapter_for("rstan"), "unknown class")
})

test_that("the base adapter refuses to build standata itself", {
  expect_error(adapter_base()$standata(resolve_model("phase3"), list()),
               "not implemented")
})

test_that("overrides reach the internal calls, post-hoc assignment does not", {
  f <- function(spec, data, train_idx = NULL) list(done = TRUE)
  good <- adapter_base(list(standata = f))
  expect_identical(body(good$internal_member("standata")), body(f))

  bad <- adapter_base()
  bad$standata <- f
  ## The list says the override is there; the closures still see the
  ## abstract version, and adapter_for() rejects that.
  expect_identical(body(bad$standata), body(f))
  expect_false(identical(body(bad$internal_member("standata")), body(f)))
  expect_error(loobench:::.lb_check_adapter(bad, "toy"),
               "INTERNAL standata")
  expect_silent(loobench:::.lb_check_adapter(good, "toy"))
})

test_that("adapter_base refuses an override name outside the interface", {
  f <- function(...) NULL
  ## A misspelled member would be carried along and never called.
  expect_error(adapter_base(list(standta = f)), "standta")
  expect_error(adapter_base(list(standta = f)), "not adapter member")
  expect_error(adapter_base(list(standata = f, y_bund = f)), "y_bund")
  ## Every name the two adapters pass is a member.
  expect_silent(invisible(adapter_base(list(
    n_obs = f, standata = f, stan_source = f, fit_sampling = f,
    extract_log_lik = f, log_lik_upars = f, p_bound = f))))
  expect_true(is.function(adapter_stan()$p_bound))
  expect_true(is.function(adapter_brms()$log_lik_upars))
})

## ── grad_log_density ──────────────────────────────────────────────────

## A fit stub whose gradient fails on the rows that `fail()` selects.
grad_fit <- function(fail) list(
  grad_log_prob = function(unconstrained_variables, jacobian) {
    u <- as.numeric(unconstrained_variables)
    if (fail(u)) stop("grad_log_prob: domain error")
    c(u[1L], -u[2L])
  })

test_that("grad_log_density reports the rows it could not evaluate", {
  u <- matrix(c(1, -1, -2, 1, 1, 1), 3L, 2L)
  ## Rows 2 and 3 fail; their gradients stay NA and one line reports them.
  expect_output(g <- adapter_base()$grad_log_density(
                  list(fit = grad_fit(function(x) x[1L] < 0)), u),
                "2 of 3 rows are NA")
  expect_equal(dim(g), dim(u))
  expect_equal(g[1L, ], c(1, -1))
  expect_true(all(is.na(g[2:3, ])))
  ## A gradient that works on every row logs nothing.
  expect_silent(g2 <- adapter_base()$grad_log_density(
                  list(fit = grad_fit(function(x) FALSE)), u))
  expect_equal(g2[, 1L], u[, 1L])
})

test_that("grad_log_density stops when every row fails", {
  u <- matrix(c(1, 2, 3, 4), 2L, 2L)
  expect_error(adapter_base()$grad_log_density(
                 list(fit = grad_fit(function(x) TRUE)), u),
               "failed on all 2 rows")
  expect_error(adapter_base()$grad_log_density(
                 list(fit = grad_fit(function(x) TRUE)), u),
               "domain error")
})
