## test-adapter-brms.R --- family resolution, the weighted standata
## builder, and the per-family log-likelihood reconstruction.
##
## No sampling happens here: `brms::make_standata()` needs no CmdStan, and
## every log-likelihood check evaluates the R path on a hand-made draws matrix
## whose expected value is written out by hand. The adapter-object tests
## skip when `adapter_base()` is not defined.

## ── Fixtures ──────────────────────────────────────────────────────────

.cache <- new.env(parent = emptyenv())

cell_data <- function(id) {
  key <- paste0("d:", id)
  if (is.null(.cache[[key]]))
    .cache[[key]] <- readRDS(lb_path(resolve_model(id)$data))
  .cache[[key]]
}

cell_standata <- function(id, train_idx = NULL) {
  if (!is.null(train_idx)) return(brms_standata(id, cell_data(id), train_idx))
  key <- paste0("s:", id)
  if (is.null(.cache[[key]]))
    .cache[[key]] <- brms_standata(id, cell_data(id))
  .cache[[key]]
}

## A draws matrix from a named list: a length-S vector becomes a scalar
## column, an S x k matrix becomes `name[1] ... name[k]`.
synth_draws <- function(pars) {
  cols <- list()
  nms <- character(0)
  for (nm in names(pars)) {
    v <- pars[[nm]]
    if (is.matrix(v)) {
      for (j in seq_len(ncol(v))) {
        cols[[length(cols) + 1L]] <- v[, j]
        nms <- c(nms, sprintf("%s[%d]", nm, j))
      }
    } else {
      cols[[length(cols) + 1L]] <- as.numeric(v)
      nms <- c(nms, nm)
    }
  }
  m <- do.call(cbind, cols)
  colnames(m) <- nms
  m
}

brms_cells <- cells_of_class("brms")

## ── Family resolution ─────────────────────────────────────────────────

test_that("resolve_brms_family resolves every brms cell to the registry family", {
  expect_length(brms_cells, 20L)
  got <- vapply(brms_cells,
                function(id) resolve_brms_family(cell_data(id))$family,
                character(1))
  want <- vapply(brms_cells, function(id) resolve_model(id)$family, character(1))
  expect_equal(got, want)
  ## Every resolved family is a family object, not a string.
  for (id in brms_cells)
    expect_true(inherits(resolve_brms_family(cell_data(id)), "family"))
})

test_that("resolve_brms_family reads all three storage conventions", {
  ## The three shapes that the cell data files use.
  expect_equal(resolve_brms_family(list(family_name = "student"))$family,
               "student")
  expect_equal(resolve_brms_family(list(family = "cumulative"))$family,
               "cumulative")
  fam <- brms::beta_binomial()
  expect_identical(resolve_brms_family(list(family = fam)), fam)
  ## A family object has priority over a name that disagrees with it.
  expect_equal(resolve_brms_family(list(family = fam,
                                        family_name = "gaussian"))$family,
               "beta_binomial")
  ## `$family_name` is canonical when `$family` is a bare string.
  expect_equal(resolve_brms_family(list(family = "gaussian",
                                        family_name = "poisson"))$family,
               "poisson")
})

test_that("resolve_brms_family refuses what it cannot resolve", {
  expect_error(resolve_brms_family(list(data = 1)), "no resolvable family")
  expect_error(resolve_brms_family(list(family_name = "no_such_family")),
               "brms does not know the family no_such_family")
  ## A brms family outside the table resolves through brms::brmsfamily().
  expect_identical(resolve_brms_family(list(family_name = "weibull"))$family, "weibull")
})

## ── Standata: the weights convention ──────────────────────────────────

test_that("the full-data standata of sleep has every row at weight 1", {
  sd <- cell_standata("sleep")
  ## 144, not 180: the shipped cell data is lme4::sleepstudy without days
  ## 0 and 1 (18 subjects x 8 days). Every sleep sweep uses this data.
  expect_equal(nrow(cell_data("sleep")$data), 144L)
  expect_equal(as.integer(sd$N), 144L)
  expect_equal(length(sd$weights), 144L)
  expect_true(all(sd$weights == 1))
  expect_type(sd, "list")
  expect_null(attr(sd, "class"))
  expect_equal(dim(sd$X), c(144L, 2L))
  expect_equal(c(as.integer(sd$Kc), as.integer(sd$M_1), as.integer(sd$N_1)),
               c(1L, 2L, 18L))
})

test_that("a fold zeroes weights instead of dropping rows", {
  ## The convention: `w_loo <- rep(1, N); w_loo[fold] <- 0` on the full
  ## data, so every fold refit sees the same N and the same design matrix.
  full <- cell_standata("sleep")
  n <- as.integer(full$N)
  sd <- cell_standata("sleep", train_idx = setdiff(seq_len(n), 1L))
  expect_equal(as.integer(sd$N), n)
  expect_equal(sd$weights[1], 0)
  expect_true(all(sd$weights[-1] == 1))
  expect_equal(sum(sd$weights), n - 1)
  ## Everything the log-likelihood reconstruction reads is unchanged, so
  ## the held-out row can still be scored from the fold refit's draws.
  expect_equal(sd$Y, full$Y)
  expect_equal(sd$X, full$X)
  expect_equal(sd$J_1, full$J_1)
  expect_equal(sd$Z_1_1, full$Z_1_1)
})

test_that("train_idx accepts a logical mask and rejects nonsense", {
  n <- as.integer(cell_standata("sleep")$N)
  mask <- rep(TRUE, n)
  mask[c(3L, 4L)] <- FALSE
  sd <- cell_standata("sleep", train_idx = mask)
  expect_equal(which(sd$weights == 0), c(3L, 4L))
  expect_error(brms_standata("sleep", cell_data("sleep"), rep(TRUE, 5)),
               "logical train_idx has length 5")
  expect_error(brms_standata("sleep", cell_data("sleep"), c(1L, 999L)),
               "outside 1:144")
  expect_error(brms_standata("sleep", list(formula = ~1)), "no \\$data frame")
})

test_that("train_idx rejects an NA, in the integer form and in the mask", {
  ## `sort()` drops an NA, so the check must run before it: `c(1, NA)`
  ## would otherwise train on observation 1 and hold out 143 rows.
  d <- cell_data("sleep")
  expect_error(brms_standata("sleep", d, c(1L, NA)), "train_idx has NA")
  expect_error(brms_standata("sleep", d, c(NA_real_, 2, 3)),
               "train_idx has NA")
  mask <- rep(TRUE, 144L)
  mask[7L] <- NA
  expect_error(brms_standata("sleep", d, mask), "train_idx has NA")
  ## A valid training set still passes.
  expect_equal(sum(brms_standata("sleep", d, 2:144)$weights), 143)
})

test_that("the standata carries the cell, the family and the training rows", {
  ## `fit_full()` and `fit_fold()` call `extract_log_lik()` before they
  ## fill `meta`, so these attributes are the only identity a freshly
  ## fitted bundle has. `lb_train_idx` follows adapter_stan's convention.
  sd <- cell_standata("sleep")
  expect_equal(attr(sd, "lb_cell"), "sleep")
  expect_equal(attr(sd, "lb_family_name"), "gaussian")
  expect_equal(attr(sd, "lb_train_idx"), seq_len(144L))
  fold <- brms_standata("sleep_t", cell_data("sleep_t"), 2:144)
  expect_equal(attr(fold, "lb_cell"), "sleep_t")
  expect_equal(attr(fold, "lb_family_name"), "student")
  expect_equal(attr(fold, "lb_train_idx"), 2:144)
  ## voice is keyed by its adapter_opts, not by a brms family.
  expect_equal(attr(cell_standata("voice"), "lb_family_name"),
               "bernoulli_logit_beta")
  ## Every brms cell gets a family the log-likelihood table knows.
  for (id in brms_cells)
    expect_true(is.function(brms_log_lik_fun(attr(cell_standata(id),
                                                  "lb_family_name"))),
                info = id)
})

test_that("a LOGO fold zeroes exactly the group's rows", {
  spec <- resolve_model("sleep_group")
  d <- cell_data("sleep_group")
  obs <- fold_obs(spec, d, 1L)
  ## Fold 1 is the first Subject in level order, contiguous in this data.
  subj <- sort(unique(d$data$Subject))[1]
  expect_equal(obs, which(d$data$Subject == subj))
  expect_length(obs, 8L)
  n <- nrow(d$data)
  sd <- brms_standata(spec, d, train_idx = setdiff(seq_len(n), obs))
  expect_equal(as.integer(sd$N), n)
  expect_equal(which(sd$weights == 0), obs)
  ## brms' own grouping index must agree with folds.R, or fold ids and
  ## `J_1` mean different subjects (the LOGO worker selects the group
  ## with `which(J_1 == fold)`).
  expect_equal(as.integer(sd$J_1), group_index(spec, d))
  expect_equal(unique(as.integer(sd$J_1)[obs]), 1L)
})

test_that("on every LOGO cell, fold f is J_1 group f", {
  ## The mixture-IS target and the integrate-loo programs index groups
  ## by `J_1`. The fold matrices, the balanced alpha and the stored
  ## results index them by fold id (`group_index()`). If the two orders
  ## differed, alpha_f would weight one group in the Stan target and
  ## another group in the importance weights.
  logo <- Filter(function(id) identical(resolve_model(id)$fold_kind, "logo"),
                 brms_cells)
  expect_gte(length(logo), 12L)
  for (id in logo) {
    spec <- resolve_model(id)
    d <- cell_data(id)
    sd <- cell_standata(id)
    expect_equal(as.integer(sd$J_1), group_index(spec, d), info = id)
    expect_equal(as.integer(sd$N_1), n_folds(spec, d), info = id)
  }
})

test_that("every brms cell builds a standata with an N-long weights vector", {
  for (id in brms_cells) {
    spec <- resolve_model(id)
    wvar <- spec$adapter_opts$weights_var %||% "weights"
    sd <- cell_standata(id)
    expect_equal(as.integer(sd$N), nrow(cell_data(id)$data),
                 info = id)
    expect_equal(length(sd[[wvar]]), as.integer(sd$N), info = id)
    expect_true(all(sd[[wvar]] == 1), info = id)
  }
})

test_that("the base Stan of every brms cell takes weights and emits no log_lik", {
  ## The reason for the two rules above: the fold is in the weights
  ## vector, and the log-likelihood has to be rebuilt in R.
  for (id in brms_cells) {
    spec <- resolve_model(id)
    src <- readLines(lb_path(spec$stan), warn = FALSE)
    wvar <- spec$adapter_opts$weights_var %||% "weights"
    expect_true(any(grepl(sprintf("vector<lower=0>\\[N\\] %s;", wvar), src)),
                info = id)
    gq <- grepl("^\\s*vector\\[N\\] log_lik;", src)
    expect_equal(any(gq), identical(id, "voice"), info = id)
  }
})

## ── Standata: voice's hand-coded horseshoe ────────────────────────────

test_that("the voice standata is the N, P, X, y, w, scale_global, mixis list", {
  sd <- cell_standata("voice")
  expect_named(sd, c("N", "P", "X", "y", "w", "scale_global", "mixis"))
  expect_equal(sd$N, 126L)
  expect_equal(sd$P, 312L)
  expect_equal(sd$P, ncol(sd$X))
  expect_equal(sd$N, nrow(sd$X))
  expect_equal(length(sd$y), sd$N)
  expect_true(all(sd$w == 1))
  expect_identical(sd$mixis, 0L)
  ## scale_global = 2 * p0 / (P - p0) / sqrt(N - 1), p0 = 10.
  expect_equal(sd$scale_global, 2 * 10 / (312 - 10) / sqrt(126 - 1))
  ## The value recorded in the data file agrees.
  expect_equal(sd$scale_global, cell_data("voice")$scale_global)
  ## `y` must not be in the design matrix.
  expect_false("y" %in% colnames(sd$X))
})

test_that("a voice fold zeroes w, the weights_var of the cell", {
  sd <- cell_standata("voice", train_idx = setdiff(1:126, c(2L, 5L)))
  expect_equal(sd$N, 126L)
  expect_equal(which(sd$w == 0), c(2L, 5L))
})

## ── R log-likelihood: gaussian, the full linear predictor ─────────────

test_that("the gaussian log-lik matches dnorm on the sleep design", {
  sd <- cell_standata("sleep")
  obs <- c(1L, 9L, 144L)
  pars <- list(
    Intercept = c(250, 260, 270),
    b         = matrix(c(10, 11, 12), 3L, 1L),
    sigma     = c(25, 30, 35),
    r_1_1     = matrix(seq_len(3L * 18L) / 10, 3L, 18L),
    r_1_2     = matrix(-seq_len(3L * 18L) / 20, 3L, 18L))
  ll <- brms_log_lik_fun("gaussian")(synth_draws(pars), sd, obs)
  expect_equal(dim(ll), c(3L, 3L))
  ## Written out by hand: centered slope, both group effects, dnorm.
  meanX <- mean(sd$X[, 2])
  want <- matrix(NA_real_, 3L, 3L)
  for (j in seq_along(obs)) {
    i <- obs[j]
    g <- as.integer(sd$J_1)[i]
    mu <- pars$Intercept + pars$b[, 1] * (sd$X[i, 2] - meanX) +
      pars$r_1_1[, g] * sd$Z_1_1[i] + pars$r_1_2[, g] * sd$Z_1_2[i]
    want[, j] <- stats::dnorm(sd$Y[i], mean = mu, sd = pars$sigma, log = TRUE)
  }
  expect_equal(ll, want)
  ## obs_idx = NULL means every observation, in order.
  all_ll <- brms_log_lik_matrix(synth_draws(pars), sd, "gaussian")
  expect_equal(dim(all_ll), c(3L, 144L))
  expect_equal(all_ll[, obs], want)
})

test_that("the log-lik path accepts a posterior draws_matrix", {
  sd <- cell_standata("sleep")
  pars <- list(Intercept = c(250, 260), b = matrix(c(10, 11), 2L, 1L),
               sigma = c(25, 30),
               r_1_1 = matrix(0, 2L, 18L), r_1_2 = matrix(0, 2L, 18L))
  m <- synth_draws(pars)
  expect_equal(brms_log_lik_matrix(posterior::as_draws_matrix(m), sd,
                                  "gaussian", obs_idx = 1:4),
               brms_log_lik_matrix(m, sd, "gaussian", obs_idx = 1:4))
})

test_that("pupil_sigma uses the per-observation distributional sigma", {
  spec <- resolve_model("pupil_sigma_group")
  opts <- spec$adapter_opts
  sd <- cell_standata("pupil_sigma_group")
  expect_false(is.null(sd[[opts$sigma_re]]))
  obs <- c(1L, 500L, 2228L)
  S <- 2L
  pars <- list(
    Intercept       = c(1.5, 1.6),
    b               = matrix(c(0.2, 0.25), S, 1L),
    r_1_1           = matrix(0, S, 20L),
    r_1_2           = matrix(0, S, 20L),
    Intercept_sigma = c(-0.5, -0.4),
    r_2_sigma_1     = matrix(seq_len(S * 20L) / 100, S, 20L))
  draws <- synth_draws(pars)
  ## No scalar `sigma` column: a homoscedastic reconstruction would fail
  ## here instead of silently using the wrong scale.
  expect_false("sigma" %in% colnames(draws))
  ll <- brms_log_lik_fun("gaussian")(draws, sd, obs, opts)
  meanX <- mean(sd$X[, 2])
  want <- matrix(NA_real_, S, length(obs))
  for (j in seq_along(obs)) {
    i <- obs[j]
    mu <- pars$Intercept + pars$b[, 1] * (sd$X[i, 2] - meanX)
    lsig <- pars$Intercept_sigma +
      pars$r_2_sigma_1[, as.integer(sd$J_2)[i]] * sd$Z_2_sigma_1[i]
    want[, j] <- stats::dnorm(sd$Y[i], mean = mu, sd = exp(lsig), log = TRUE)
  }
  expect_equal(ll, want)
})

test_that("the distributional sigma reads the names of adapter_opts exactly", {
  ## `opts$sigma_re` with `$` answers with `sigma_re_par` when the entry
  ## declares only the second name, and the random-effect term of the
  ## scale is then dropped without a message.
  sd <- list(N = 3L, Y = c(1, 2, 3), Kc = 0L, M_1 = 0L, M_2 = 1L,
             J_2 = c(1L, 2L, 1L), Z_2_sigma_1 = c(1, 0.5, 2))
  S <- 2L
  pars <- list(Intercept = c(1.5, 1.6), Intercept_sigma = c(-0.5, -0.4),
               r_2_sigma_1 = matrix(c(0.1, 0.2, 0.3, 0.4), S, 2L))
  draws <- synth_draws(pars)
  opts <- list(sigma_re_par = "r_2_sigma_1")
  ll <- brms_log_lik_fun("gaussian")(draws, sd, 1:3, opts)
  want <- matrix(NA_real_, S, 3L)
  for (i in 1:3) {
    lsig <- pars$Intercept_sigma +
      pars$r_2_sigma_1[, sd$J_2[i]] * sd$Z_2_sigma_1[i]
    want[, i] <- stats::dnorm(sd$Y[i], mean = pars$Intercept,
                              sd = exp(lsig), log = TRUE)
  }
  expect_equal(ll, want)
  ## The same result with every name declared.
  expect_equal(brms_log_lik_fun("gaussian")(
    draws, sd, 1:3, list(sigma_re = "Z_2_sigma_1",
                         sigma_re_par = "r_2_sigma_1")), want)
})

test_that(".lb_dup_has_sigma_re names the gaussian cells with a sigma random effect", {
  ## The `has_sigma_re` argument of `.lb_check_single_grouping()`: the
  ## R log-likelihood path and `check_cell()` ask the same question.
  sd <- cell_standata("pupil_sigma_group")
  opts <- resolve_model("pupil_sigma_group")$adapter_opts
  expect_true(.lb_dup_has_sigma_re(sd, "gaussian", opts))
  expect_true(.lb_dup_has_sigma_re(sd, "gaussian"))
  ## Another family with the same standata has no sigma random effect.
  expect_false(.lb_dup_has_sigma_re(sd, "bernoulli", opts))
  ## A cell without the declaration, and an unknown name.
  expect_false(.lb_dup_has_sigma_re(cell_standata("sleep"), "gaussian"))
  expect_false(.lb_dup_has_sigma_re(sd, "gaussian", list(sigma_re = "Z_9_x")))
})

test_that("a second grouping factor on mu is refused, not dropped", {
  sd <- cell_standata("pupil_sigma_group")
  ## Same standata, but claimed for a family that has no sigma RE: the
  ## M_2 block would be silently missing from mu.
  draws <- synth_draws(list(Intercept = c(0, 0), b = matrix(0, 2L, 1L),
                            r_1_1 = matrix(0, 2L, 20L),
                            r_1_2 = matrix(0, 2L, 20L)))
  expect_error(brms_log_lik_fun("bernoulli")(draws, sd, 1:3),
               "a second grouping factor")
})

## ── R log-likelihood: one check per remaining family ─────────────────
## Population slopes and group effects are set to 0, so the expected
## value is a one-line density and the test checks the density branch, the
## intercept or cutpoint handling and the offset, without repeating the
## linear-predictor algebra of the gaussian test above.

test_that("the student log-lik is dt / sigma on sleep_t", {
  sd <- cell_standata("sleep_t")
  S <- 2L
  pars <- list(Intercept = c(250, 260), b = matrix(0, S, 1L),
               sigma = c(20, 22), nu = c(4, 7),
               r_1_1 = matrix(0, S, 18L), r_1_2 = matrix(0, S, 18L))
  obs <- c(1L, 100L)
  ll <- brms_log_lik_fun("student")(synth_draws(pars), sd, obs)
  want <- vapply(obs, function(i)
    stats::dt((sd$Y[i] - pars$Intercept) / pars$sigma, df = pars$nu,
              log = TRUE) - log(pars$sigma), numeric(S))
  expect_equal(ll, want)
})

test_that("the poisson log-lik uses the offset on roaches", {
  sd <- cell_standata("roaches")
  expect_false(is.null(sd$offsets))
  S <- 2L
  pars <- list(Intercept = c(2, 2.5), b = matrix(0, S, 3L),
               r_1_1 = matrix(0, S, 262L))
  obs <- c(1L, 262L)
  ll <- brms_log_lik_fun("poisson")(synth_draws(pars), sd, obs)
  want <- vapply(obs, function(i)
    stats::dpois(sd$Y[i], lambda = exp(pars$Intercept + sd$offsets[i]),
                 log = TRUE), numeric(S))
  expect_equal(ll, want)
})

test_that("the negbinomial log-lik uses shape as the size", {
  sd <- cell_standata("roaches_nb")
  S <- 2L
  pars <- list(Intercept = c(2, 2.5), b = matrix(0, S, 3L), shape = c(0.5, 1.5))
  obs <- c(1L, 262L)
  ll <- brms_log_lik_fun("negbinomial")(synth_draws(pars), sd, obs)
  want <- vapply(obs, function(i)
    stats::dnbinom(sd$Y[i], mu = exp(pars$Intercept + sd$offsets[i]),
                   size = pars$shape, log = TRUE), numeric(S))
  expect_equal(ll, want)
})

test_that("the bernoulli log-lik is dbinom at size 1 on bangladesh", {
  sd <- cell_standata("bangladesh_group")
  S <- 2L
  pars <- list(Intercept = c(-0.5, 0.25), b = matrix(0, S, 1L),
               r_1_1 = matrix(0, S, 60L), r_1_2 = matrix(0, S, 60L))
  obs <- c(1L, 2L)
  ll <- brms_log_lik_fun("bernoulli")(synth_draws(pars), sd, obs)
  want <- vapply(obs, function(i)
    stats::dbinom(sd$Y[i], size = 1L, prob = stats::plogis(pars$Intercept),
                  log = TRUE), numeric(S))
  expect_equal(ll, want)
})

test_that("the beta_binomial log-lik uses trials and phi on gcse_bb", {
  sd <- cell_standata("gcse_bb_group")
  expect_false(is.null(sd$trials))
  S <- 2L
  pars <- list(Intercept = c(0.1, -0.2), b = matrix(0, S, 1L),
               phi = c(3, 10), r_1_1 = matrix(0, S, 73L))
  obs <- c(1L, 1725L)
  ll <- brms_log_lik_fun("beta_binomial")(synth_draws(pars), sd, obs)
  p <- stats::plogis(pars$Intercept)
  want <- vapply(obs, function(i) {
    a <- p * pars$phi
    b <- (1 - p) * pars$phi
    tr <- as.numeric(sd$trials)[i]
    y <- sd$Y[i]
    lchoose(tr, y) + lbeta(y + a, tr - y + b) - lbeta(a, b)
  }, numeric(S))
  expect_equal(ll, want)
})

test_that("the cumulative log-lik handles first, middle and last category", {
  sd <- cell_standata("verbagg_m1_group")
  nthres <- 2L
  K_cats <- nthres + 1L
  S <- 2L
  pars <- list(b = matrix(0, S, as.integer(sd$Kc)),
               Intercept = matrix(c(-1, -0.8, 1, 1.2), S, nthres),
               r_1_1 = matrix(0, S, 316L), r_1_2 = matrix(0, S, 316L),
               r_1_3 = matrix(0, S, 316L))
  ## One observation per response category, so all three branches run.
  obs <- vapply(seq_len(K_cats), function(k) which(as.integer(sd$Y) == k)[1],
                integer(1))
  expect_false(anyNA(obs))
  ll <- brms_log_lik_fun("cumulative")(synth_draws(pars), sd, obs)
  cuts <- pars$Intercept
  want <- cbind(log(stats::plogis(cuts[, 1])),
                log(stats::plogis(cuts[, 2]) - stats::plogis(cuts[, 1])),
                log(stats::plogis(-cuts[, 2])))
  expect_equal(ll, want)
  ## The cutpoints are not the mean intercept: `Intercept` here is a
  ## vector, and the population part centers all K columns.
  expect_equal(as.integer(sd$Kc), as.integer(sd$K))
})

test_that("the voice log-lik is bernoulli-logit on X beta", {
  sd <- cell_standata("voice")
  S <- 2L
  beta <- matrix(seq_len(S * sd$P) / (S * sd$P) - 0.5, S, sd$P)
  draws <- synth_draws(list(beta = beta))
  obs <- c(1L, 126L)
  ll <- brms_log_lik_fun("bernoulli_logit_beta")(draws, sd, obs)
  want <- vapply(obs, function(i) {
    eta <- as.numeric(beta %*% sd$X[i, ])
    stats::dbinom(sd$y[i], size = 1L, prob = stats::plogis(eta), log = TRUE)
  }, numeric(S))
  expect_equal(ll, want)
  ## The registry declares this key for the cell.
  expect_equal(resolve_model("voice")$adapter_opts$log_lik_upars,
               "bernoulli_logit_beta")
})

test_that("brms_log_lik_fun names the families it knows", {
  expect_error(brms_log_lik_fun("weibull"), "no log-lik for family weibull")
  expect_error(brms_log_lik_fun("weibull"), "beta_binomial")
  for (f in c("gaussian", "student", "poisson", "negbinomial", "bernoulli",
              "beta_binomial", "cumulative", "bernoulli_logit_beta"))
    expect_true(is.function(brms_log_lik_fun(f)), info = f)
})

## ── log_lik extraction ────────────────────────────────────────────────

test_that("a stored log_lik matrix takes precedence over everything else", {
  m <- matrix(1:6, 2L, 3L)
  expect_identical(brms_extract_log_lik(list(log_lik = m)), m)
})

test_that("the generated-quantities path is preferred and index-ordered", {
  ## The test puts the columns out of numeric order: `log_lik[10]` sorts
  ## before `log_lik[2]` alphabetically.
  m <- cbind(`log_lik[1]` = c(1, 2), `log_lik[10]` = c(19, 20),
             `log_lik[2]` = c(3, 4), lp__ = c(0, 0))
  m <- m[, c("log_lik[10]", "lp__", "log_lik[1]", "log_lik[2]")]
  ll <- brms_extract_log_lik(list(draws = m, standata = list(N = 3L)))
  expect_equal(dim(ll), c(2L, 3L))
  expect_equal(ll, matrix(c(1, 2, 3, 4, 19, 20), 2L, 3L))
})

test_that("the R path is used when the program emits no log_lik", {
  sd <- cell_standata("sleep")
  pars <- list(Intercept = c(250, 260), b = matrix(0, 2L, 1L),
               sigma = c(25, 30), r_1_1 = matrix(0, 2L, 18L),
               r_1_2 = matrix(0, 2L, 18L))
  draws <- synth_draws(pars)
  b_meta <- list(draws = draws, standata = sd,
                 meta = list(family_name = "gaussian"))
  expect_equal(brms_extract_log_lik(b_meta),
               brms_log_lik_matrix(draws, sd, "gaussian"))
  ## The family may also be an object, or be resolved from the spec.
  b_fam <- list(draws = draws, standata = sd,
                meta = list(family = brms::brmsfamily("gaussian")))
  expect_equal(brms_extract_log_lik(b_fam), brms_extract_log_lik(b_meta))
  b_spec <- list(draws = draws, standata = sd, spec = "sleep")
  expect_equal(brms_extract_log_lik(b_spec), brms_extract_log_lik(b_meta))
  ## The standata attribute alone is enough. That is the situation when
  ## `fit_full()` calls extract_log_lik().
  b_attr <- list(draws = draws, standata = sd)
  expect_equal(attr(sd, "lb_family_name"), "gaussian")
  expect_equal(brms_extract_log_lik(b_attr), brms_extract_log_lik(b_meta))
  ## Strip the attributes and there is nothing left to resolve from.
  bare <- sd
  attributes(bare) <- list(names = names(bare))
  expect_error(brms_extract_log_lik(list(draws = draws, standata = bare)),
               "no \\$meta\\$family_name")
})

test_that("the pupil_sigma bundle keeps its per-observation sigma", {
  ## The sigma_* adapter_opts reach the density through the cell id on the
  ## standata, so a bundle with no meta still gets the right scale.
  sd <- cell_standata("pupil_sigma_group")
  S <- 2L
  draws <- synth_draws(list(
    Intercept = c(1.5, 1.6), b = matrix(0, S, 1L),
    r_1_1 = matrix(0, S, 20L), r_1_2 = matrix(0, S, 20L),
    Intercept_sigma = c(-0.5, -0.4),
    r_2_sigma_1 = matrix(seq_len(S * 20L) / 100, S, 20L)))
  ll <- brms_extract_log_lik(list(draws = draws, standata = sd))
  expect_equal(dim(ll), c(S, as.integer(sd$N)))
  expect_true(all(is.finite(ll)))
  expect_equal(ll, brms_log_lik_matrix(draws, sd, "gaussian",
                                       opts = resolve_model("pupil_sigma_group")$adapter_opts))
})

test_that("voice takes the generated-quantities path from its own draws", {
  sd <- cell_standata("voice")
  gq <- matrix(seq_len(2L * sd$N) / 100, 2L, sd$N)
  colnames(gq) <- sprintf("log_lik[%d]", seq_len(sd$N))
  ll <- brms_extract_log_lik(list(draws = gq, standata = sd, spec = "voice"))
  expect_equal(ll, unname(gq))
})

## ── log_lik_upars ─────────────────────────────────────────────────────

test_that("brms log_lik_upars refuses an empty obs_idx", {
  ## `brms_log_lik_matrix()` with no observation returns an S x 0 matrix,
  ## and `rowSums()` of it is a fold log-likelihood of 0.
  bundle <- list(fit = list(), standata = cell_standata("sleep"),
                 meta = list(family_name = "gaussian"))
  expect_error(brms_log_lik_upars(bundle, integer(0)), "obs_idx is empty")
  expect_true(is.function(brms_log_lik_upars(bundle, c(1L, 2L))))
})

## ── The adapter object ────────────────────────────────────────────────

test_that("adapter_brms overrides n_obs, standata and extract_log_lik", {
  skip_if_not(exists("adapter_base", mode = "function"),
              "adapter_base() not implemented yet")
  ad <- adapter_brms()
  base <- adapter_base()
  expect_equal(ad$n_obs(resolve_model("sleep"), cell_data("sleep")), 144L)
  expect_equal(ad$standata("sleep", cell_data("sleep"))$N,
               cell_standata("sleep")$N)
  sd <- cell_standata("sleep")
  n <- as.integer(sd$N)
  expect_equal(which(ad$standata("sleep", cell_data("sleep"),
                                 setdiff(seq_len(n), 7L))$weights == 0), 7L)
  ## Everything else comes from the base adapter unchanged. The overrides
  ## are installed through `adapter_base(overrides = )`, so the inherited
  ## closures are in a different environment than a bare
  ## `adapter_base()`'s: compare bodies and formals, not identity.
  ## `stan_source` is an override (the generated-quantities path); on a
  ## table family it returns the base program unchanged.
  expect_identical(as.character(ad$stan_source("sleep", "base", cell_data("sleep"))),
                   base$stan_source("sleep", "base"))
  for (f in c("load_data", "fit_full", "fit_fold",
              "log_lik_fold", "log_density", "unconstrain",
              "integrated_log_lik")) {
    expect_identical(body(ad[[f]]), body(base[[f]]), info = f)
    expect_identical(formals(ad[[f]]), formals(base[[f]]), info = f)
  }
  ## The override also applies to the internal calls: `fit_full()` resolves
  ## `standata()` through the same `self` as the override.
  expect_identical(environment(ad$fit_full)$self$standata, ad$standata)
})
