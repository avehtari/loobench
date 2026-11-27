## test-est-isc.R --- `psis_int_la_isc`, the split-RQMC ISC correction.
##
## The estimator runs a `*_la_isc_gq_ext.stan` shell as standalone
## generated quantities. The shell needs `laplace_latent_solve_tol`
## (CmdStan 2.40.0 or later). This file tests all steps except the
## compile and the GQ run:
##
##   1. availability: the six `la` cells resolve to their shell, the
##      other 21 cells refuse;
##   2. the fitted-params contract: the parameters each shell declares;
##   3. the GQ standata: exactly the control fields each shell declares,
##      at the registry defaults, plus the capability check and the
##      completeness check;
##   4. the replicate debias, against the closed forms of
##      `METHODS.md` §8.6 ("Debias of the replicates");
##   5. the estimator, called with a pre-seeded memo, against
##      `psis_elpd_fold()`;
##   6. the refusals: no fit, no shell, no R engine, no Sobol'.

# ── Helpers ────────────────────────────────────────────────────────────

## The six cells whose registry entry declares an ISC shell.
LB_ISC_CELLS <- c("verbagg_group", "verbagg_m1_group", "verbagg_m2_group",
                  "verbagg_m3_group", "gcse_bb_group", "bangladesh_group")

## Every control name a shell can declare. `tolerance` and `solver` are
## the embedded-Laplace solver controls; the rest is the split-RQMC
## block; `preint_G`, `gh_x` and `gh_w` are the verbagg-only
## pre-integration fields; `isc_group` is the group selector of the three
## shells that `brute_int_la_isc` and the MixIS ISC methods run on.
LB_ISC_CONTROL_NAMES <- c("tolerance", "solver",
                          "M_IS", "qmc_mode", "R_med", "nu_prop",
                          "psis_smooth", "nu_mode", "nu_probe_r", "nu_grid",
                          "nu_lam_max", "nu_lam_normal",
                          "split_mode", "split_variant", "split_probe_r",
                          "preint_G", "gh_x", "gh_w", "isc_group")

## The cells whose shell declares the group selector `isc_group`. These
## are the cells where the mixture and brute-force ISC methods resolve.
LB_ISC_GROUP_CELLS <- c("verbagg_group", "gcse_bb_group", "bangladesh_group")

## The three ISC methods that run on other draws than the full fit.
LB_ISC_CV_METHODS <- c("brute_int_la_isc", "mixis_int_la_isc",
                       "mixis_bal_int_la_isc")

## A base standata that declares every variable the shell wants, at a
## sentinel value, so "which fields did the helper set" is decidable.
lb_isc_base <- function(path) {
  v <- stan_data_vars(path)
  stats::setNames(as.list(rep(-999L, length(v))), v)
}

## A bundle whose `$fit` is a stub: enough for `.lb_int_require_fit()`
## and `.lb_n_chains()`, never enough to run Stan.
lb_isc_bundle <- function(S = 800L, n_chains = 4L, cell = "gcse_bb_group") {
  draws <- posterior::as_draws_matrix(
    matrix(stats::rnorm(S * 2L), S, 2L, dimnames = list(NULL, c("a", "b"))))
  fit_bundle(fit = list(num_chains = function() n_chains), model = NULL,
             standata = list(N = 1L), draws = draws, log_lik = NULL,
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.2),
             meta = list(cell = cell, rep_id = 1L, target = "full",
                         S = S, seed = 1L))
}

## A plausible corrected integrated log-likelihood matrix.
lb_isc_matrix <- function(S = 800L, n = 73L, seed = 20260921L) {
  set.seed(seed)
  m <- matrix(0, S, n)
  for (j in seq_len(n))
    m[, j] <- -4 - 0.1 * j + stats::rt(S, df = 5) * (0.2 + 0.02 * j)
  m
}

lb_isc_sampling <- list(chains = 4L)

# ── 1. Availability ────────────────────────────────────────────────────

test_that("the six `la` cells resolve to their ISC shell, the other 21 refuse", {
  ## The call-time refusal. `resolve_methods()` refuses the method first
  ## (`requires_program = "isc"`). This check covers the other cases: a
  ## direct estimator call, a declared path that does not exist, and a
  ## caller that bypasses `resolve_methods()`. Only this message names
  ## the cells that have a shell.
  ids <- registry_ids()
  expect_length(setdiff(ids, LB_ISC_CELLS), 21L)
  for (id in ids) {
    if (id %in% LB_ISC_CELLS) {
      p <- isc_stan_file(id)
      expect_true(file.exists(p), info = id)
      expect_match(basename(p), "_la_isc_gq_ext\\.stan$", info = id)
      expect_identical(basename(p), sprintf("%s_la_isc_gq_ext.stan", id),
                       info = id)
    } else {
      expect_error(isc_stan_file(id), "not available on cell", info = id)
    }
  }
})

test_that("resolve_methods DOES restrict the method to those cells", {
  ## `METHOD_REGISTRY$psis_int_la_isc$requires_program` is `"isc"`,
  ## so the registry expresses per-cell availability.
  ## `sleep_group` is a LOGO cell with no ISC shell: naming the method is
  ## an error, and `headline` excludes it. Without the field, both would
  ## resolve the method and the task would fail after the full fit.
  expect_error(resolve_methods("psis_int_la_isc",
                               resolve_model("sleep_group")),
               "isc")
  expect_false("psis_int_la_isc" %in%
                 resolve_methods("headline", resolve_model("sleep_group")))
  expect_error(isc_stan_file("sleep_group"), "programs\\$isc")
  ## The six cells that ship a shell resolve it, by id and by keyword.
  for (id in LB_ISC_CELLS) {
    expect_identical(resolve_methods("psis_int_la_isc", resolve_model(id)),
                     "psis_int_la_isc", info = id)
    expect_true("psis_int_la_isc" %in%
                  resolve_methods("headline", resolve_model(id)), info = id)
  }
  ## The three `verbagg_m*` cells also restrict themselves through
  ## `methods_supported`; the two rules agree.
  for (id in c("verbagg_m1_group", "verbagg_m2_group", "verbagg_m3_group"))
    expect_true("psis_int_la_isc" %in%
                  resolve_model(id)$methods_supported, info = id)
  ## A LOO cell is refused earlier, on `fold_kinds = "logo"`.
  expect_error(resolve_methods("psis_int_la_isc", resolve_model("sleep")),
               "not valid on cell")
})

test_that("the registry carries the default ISC configuration", {
  ## `METHODS.md` §8.6: MIS=64 QMC=2 NU=0 CHAINS=1 R=2 SPLIT=1
  ## SPLITVAR=2 SPLIT_R=3, engine stan.
  cfg <- METHOD_REGISTRY$psis_int_la_isc$config
  expect_identical(cfg$mis, 64L)
  expect_identical(cfg$qmc, 2L)
  expect_equal(cfg$nu, 0)
  expect_identical(cfg$chains, 1L)
  expect_identical(cfg$r, 2L)
  expect_identical(cfg$split, 1L)
  expect_identical(cfg$splitvar, 2L)
  expect_equal(cfg$split_r, 3)
  expect_identical(cfg$engine, "stan")
  expect_identical(cfg$mode, "la")
  expect_identical(method_columns("psis_int_la_isc"),
                   c("elpd_psis_int_la_isc", "mcse_psis_int_la_isc",
                     "mcse_psis_int_la_isc_loopkg",
                     "k_psis_int_la_isc", "mcse_psis_int_la_isc_ij",
                     "bias_jensen_truncgpd_psis_int_la_isc",
                     "la_isc_engine_used"))
})

# ── 2. The fitted-params contract ──────────────────────────────────────

test_that("the uncorrelated cells declare no L_1 and gcse_bb declares phi", {
  expect_false("L_1" %in% isc_parameters("verbagg_m3_group"))
  expect_true("L_1" %in% isc_parameters("verbagg_group"))
  expect_true("phi" %in% isc_parameters("gcse_bb_group"))
  ## `r_1_*` are the per-group warm starts and must number M_1.
  expect_length(grep("^r_1_", isc_parameters("verbagg_m3_group")), 12L)
  expect_length(grep("^r_1_", isc_parameters("gcse_bb_group")), 1L)
})

# ── 3. The GQ standata ─────────────────────────────────────────────────

test_that("isc_standata sets exactly the controls each shell declares", {
  b12 <- list(tolerance = 1e-6, solver = 1L, M_IS = 64L, qmc_mode = 2L,
              R_med = 2L, nu_prop = 0, psis_smooth = 0L, nu_mode = 0L,
              nu_probe_r = 3.0, nu_grid = 161L, nu_lam_max = 0.4,
              nu_lam_normal = 0.01, split_mode = 1L, split_variant = 2L,
              split_probe_r = 3, preint_G = 0L, gh_x = numeric(0),
              gh_w = numeric(0), isc_group = 0L)
  for (id in LB_ISC_CELLS) {
    path <- isc_stan_file(id)
    declared <- stan_data_vars(path)
    base <- lb_isc_base(path)
    sd <- isc_standata(id, list(), base)
    ## Nothing the shell does not declare, and nothing missing: CmdStan
    ## errors on a declared variable it does not receive, and silently
    ## ignores one it does not declare.
    expect_identical(names(sd), declared, info = id)
    ## The fields the helper wrote are exactly the declared controls.
    changed <- names(base)[!vapply(names(base),
                                   function(n) identical(sd[[n]], base[[n]]),
                                   logical(1))]
    expect_setequal(changed, intersect(declared, LB_ISC_CONTROL_NAMES))
    ## ... at the registry default values.
    for (nm in intersect(declared, LB_ISC_CONTROL_NAMES))
      expect_equal(sd[[nm]], b12[[nm]], info = sprintf("%s: %s", id, nm))
  }
})

test_that("every shell declares the whole split-RQMC control block", {
  ## cmdstanr drops a data field that the shell does not declare. Then
  ## the run silently uses another configuration than its label says.
  core <- setdiff(LB_ISC_CONTROL_NAMES,
                  c("preint_G", "gh_x", "gh_w", "isc_group"))
  for (id in LB_ISC_CELLS)
    expect_true(all(core %in% stan_data_vars(isc_stan_file(id))), info = id)
  ## Pre-integration is verbagg-only and is off everywhere.
  expect_true("preint_G" %in% stan_data_vars(isc_stan_file("verbagg_group")))
  expect_false("preint_G" %in% stan_data_vars(isc_stan_file("gcse_bb_group")))
  expect_identical(LB_ISC_FIXED$preint_G, 0L)
  ## The group selector is declared by the three cells whose shell the
  ## mixture and brute-force ISC methods run on, and by no other.
  for (id in LB_ISC_CELLS)
    expect_identical("isc_group" %in% stan_data_vars(isc_stan_file(id)),
                     id %in% LB_ISC_GROUP_CELLS, info = id)
})

test_that("the ISC controls override the integrate-loo ones of the same name", {
  ## `tolerance` / `solver` are also integrate-loo controls. The ISC
  ## values are the non-tunable ones (1e-2 moves the verbagg cell total
  ## 22 -> 66; solver 2 returns NaN silently).
  path <- isc_stan_file("bangladesh_group")
  base <- lb_isc_base(path)
  base$tolerance <- 1e-2
  base$solver <- 3L
  sd <- isc_standata("bangladesh_group", list(), base)
  expect_equal(sd$tolerance, LB_INTEGRATE_CONTROLS$tolerance)
  expect_identical(sd$solver, LB_INTEGRATE_CONTROLS$solver)
})

test_that("a non-default config reaches the standata", {
  path <- isc_stan_file("gcse_bb_group")
  sd <- isc_standata("gcse_bb_group",
                     list(mis = 256L, qmc = 0L, r = 1L, nu = 7,
                          split = 0L, split_r = sqrt(2)),
                     lb_isc_base(path))
  expect_identical(sd$M_IS, 256L)
  expect_identical(sd$qmc_mode, 0L)
  expect_identical(sd$R_med, 1L)
  expect_equal(sd$nu_prop, 7)
  expect_identical(sd$split_mode, 0L)
  expect_equal(sd$split_probe_r, sqrt(2))
  ## `split_variant` keeps its default value: it is inert at split_mode = 0,
  ## and the shell's `int<lower=1, upper=2>` rejects 0.
  expect_identical(sd$split_variant, 2L)
})

test_that("an ACTIVE option the shell does not declare is a hard error", {
  ## The capability check, in the direction cmdstanr cannot check. No
  ## production shell is missing a control, so the test runs the check
  ## against a program that is not an ISC shell at all.
  fake <- list(id = "fake_cell_without_split",
               programs = list(isc = "stan/gcse_bb_brms_integrate_loo.stan"))
  base <- lb_isc_base(lb_path(fake$programs$isc))
  expect_error(isc_standata(fake, list(), base), "does NOT declare")
  expect_error(isc_standata(fake, list(), base), "split_mode")
  ## Off-valued options never fail the capability check: the same shell is
  ## accepted with the split, the lattice and the pairing all switched off.
  sd <- isc_standata(fake, list(split = 0L, qmc = 0L, r = 1L), base)
  expect_equal(sd$tolerance, 1e-6)
  expect_false("split_mode" %in% names(sd))
})

test_that("a standata that is not the cell's own is refused by name", {
  ## A wrong standata (for example an R engine `prep` object) must fail:
  ## otherwise a rep has zero ISC columns and exit code 0.
  path <- isc_stan_file("gcse_bb_group")
  base <- lb_isc_base(path)
  base$Y <- NULL
  base$J_1 <- NULL
  expect_error(isc_standata("gcse_bb_group", list(), base), "declares Y, J_1")
  expect_error(isc_standata("gcse_bb_group", list(), base), "full-data")
})

test_that("the mixture flags never reach an integrated GQ", {
  ## A mixture-tilted data set would silently change the integrand.
  path <- isc_stan_file("gcse_bb_group")
  base <- lb_isc_base(path)
  base$mixis <- 1L
  base$mixis_alpha <- c(0.5, 0.5)
  sd <- isc_standata("gcse_bb_group", list(), base)
  expect_false(any(c("mixis", "mixis_alpha") %in% names(sd)))
})

test_that("an invalid config is refused before anything is compiled", {
  path <- isc_stan_file("gcse_bb_group")
  base <- lb_isc_base(path)
  expect_error(isc_standata("gcse_bb_group", list(qmc = 3L), base),
               "Sobol")
  expect_error(isc_standata("gcse_bb_group", list(splitvar = 0L), base),
               "config\\$splitvar")
  expect_error(isc_standata("gcse_bb_group", list(mis = 0L), base),
               "config\\$mis")
  expect_error(isc_standata("gcse_bb_group", list(r = 0L), base),
               "config\\$r")
  expect_error(isc_standata("gcse_bb_group", list(nu = -1), base),
               "config\\$nu")
  expect_error(isc_standata("gcse_bb_group", list(split_r = 0), base),
               "config\\$split_r")
})

# ── 4. The replicate debias ────────────────────────────────────────────

test_that("the paired debias is logmeanexp plus s^2 / (2R)", {
  ## `METHODS.md` §8.6: average the weights on the natural
  ## scale first, then add `s^2 / (2R)`, which at R = 2 is (a - b)^2 / 8.
  set.seed(4L)
  s <- 5L
  n1 <- 3L
  a <- matrix(stats::rnorm(s * n1, -3, 0.5), s, n1)
  b <- a + matrix(stats::rnorm(s * n1, 0, 0.05), s, n1)
  arr <- array(c(a, b), c(s, n1, 2L))
  got <- isc_combine_replicates(arr, NULL, list())
  expect_identical(got$kind, "paired_repvar")
  expect_equal(got$log_lik, log((exp(a) + exp(b)) / 2) + (a - b)^2 / 8,
               tolerance = 1e-12)
  ## The uncorrected matrix (`raw`) is replicate 1, untouched.
  expect_equal(got$raw, a, tolerance = 1e-14)
  ## The debias is upward: by Jensen's inequality, log(mean) is biased down.
  expect_true(all(got$log_lik >= got$raw - 1e-9 | got$log_lik > log((exp(a) + exp(b)) / 2) - 1e-9))
  expect_true(all(got$s2 >= 0))
})

test_that("single-shot MC uses the closed form and single-shot RQMC uses none", {
  ## The closed form is an IID result; under a lattice it overcorrects by
  ## the variance-reduction factor (+0.19 nat at M_IS = 128), so there is
  ## no valid debias for single-shot RQMC and the code applies none.
  a <- matrix(c(-3, -3.2, -2.9, -3.1), 2L, 2L)
  ess <- matrix(c(40, 50, 60, 32), 2L, 2L)
  arr <- array(a, c(2L, 2L, 1L))
  mc <- isc_combine_replicates(arr, ess, list(r = 1L, qmc = 0L, mis = 64L))
  expect_identical(mc$kind, "ess_closed_form")
  expect_equal(mc$log_lik, a + 1 / (2 * ess) - 1 / (2 * 64), tolerance = 1e-12)
  qmc <- isc_combine_replicates(arr, ess, list(r = 1L, qmc = 2L))
  expect_identical(qmc$kind, "none_invalid_under_qmc")
  expect_equal(qmc$log_lik, a, tolerance = 1e-14)
  expect_null(qmc$s2)
  expect_error(isc_combine_replicates(arr, NULL, list(r = 1L, qmc = 0L)),
               "needs ess_isc")
  expect_error(isc_combine_replicates(a, NULL, list()), "S x N_1 x R")
})

test_that("debias = \"none\" is the plain replicate mean", {
  ## `brute_int_la_isc` averages `exp()` of the column afterwards, so the
  ## replicate mean on the natural scale is already unbiased for
  ## `M_g(theta_s)` and the log-scale term would be an overcorrection.
  set.seed(5L)
  s <- 4L
  n1 <- 3L
  a <- matrix(stats::rnorm(s * n1, -3, 0.5), s, n1)
  b <- a + matrix(stats::rnorm(s * n1, 0, 0.05), s, n1)
  arr <- array(c(a, b), c(s, n1, 2L))
  plain <- isc_combine_replicates(arr, NULL, list(), debias = "none")
  expect_identical(plain$kind, "natural_mean")
  expect_equal(plain$log_lik, log((exp(a) + exp(b)) / 2), tolerance = 1e-12)
  ## The log-scale form is the same mean plus `s^2 / (2R)`.
  logd <- isc_combine_replicates(arr, NULL, list())
  expect_equal(logd$log_lik - plain$log_lik, (a - b)^2 / 8, tolerance = 1e-12)
  expect_true(all(logd$log_lik >= plain$log_lik))
  ## `raw` is replicate 1 and `s2` is the same in both forms.
  expect_equal(plain$raw, a, tolerance = 1e-14)
  expect_equal(plain$s2, logd$s2, tolerance = 1e-14)
  ## One replicate: the plain mean is that estimate, and no closed form
  ## runs even at `qmc = 0`.
  one <- isc_combine_replicates(array(a, c(s, n1, 1L)), NULL,
                                list(r = 1L, qmc = 0L, mis = 64L),
                                debias = "none")
  expect_equal(one$log_lik, a, tolerance = 1e-14)
  expect_null(one$s2)
  expect_identical(one$kind, "natural_mean")
  ## The default is the log-scale form, and an unknown value is refused.
  expect_identical(isc_combine_replicates(arr, NULL, list())$kind,
                   "paired_repvar")
  expect_error(isc_combine_replicates(arr, NULL, list(), debias = "nope"))
})

test_that("a cell that is -Inf in every replicate stays -Inf", {
  ## A draw at which the group likelihood vanishes is `-Inf` in every
  ## replicate. Its mean on the natural scale is 0, so the combination
  ## must give `-Inf`, which `logSumExp()` reads as a zero contribution.
  ## The shift of the combination would compute `-Inf - (-Inf)` and give
  ## NaN, which would make the whole fold NA.
  s <- 2L
  n1 <- 3L
  a <- matrix(c(-1, -2, -Inf, -Inf, NaN, NaN), s, n1)
  arr <- array(c(a, a), c(s, n1, 2L))
  got <- .lb_isc_logmeanexp(arr)
  expect_identical(got[, 2L], c(-Inf, -Inf))
  expect_equal(got[, 1L], a[, 1L], tolerance = 1e-14)
  ## A NaN cell stays NaN: its maximum is NaN, and no value of the cell
  ## is usable.
  expect_true(all(is.nan(got[, 3L])))
  ## Through the combination, in both debias forms.
  expect_identical(isc_combine_replicates(arr, NULL, list(),
                                          debias = "none")$log_lik[, 2L],
                   c(-Inf, -Inf))
  ## One finite replicate and one `-Inf` give the mean of the two, which
  ## is finite: `log((0 + exp(-1)) / 2)`.
  mix <- array(c(matrix(-Inf, s, n1), matrix(-1, s, n1)), c(s, n1, 2L))
  expect_equal(.lb_isc_logmeanexp(mix), matrix(-1 - log(2), s, n1),
               tolerance = 1e-12)
})

test_that("a one-group pass leaves the other groups non-finite", {
  ## With `isc_group = f` the shell computes group `f` only, so every
  ## other (draw, group) cell is NaN in every replicate. The combination
  ## runs per cell, so column `f` equals the value of a pass that
  ## computed every group.
  set.seed(6L)
  s <- 5L
  n1 <- 4L
  f <- 3L
  a <- matrix(stats::rnorm(s * n1, -2, 0.4), s, n1)
  b <- a + matrix(stats::rnorm(s * n1, 0, 0.05), s, n1)
  one_group <- function(m) {
    out <- matrix(NaN, s, n1)
    out[, f] <- m[, f]
    out
  }
  full <- array(c(a, b), c(s, n1, 2L))
  one <- array(c(one_group(a), one_group(b)), c(s, n1, 2L))
  for (d in c("log", "none")) {
    got <- isc_combine_replicates(one, NULL, list(), debias = d)
    ref <- isc_combine_replicates(full, NULL, list(), debias = d)
    expect_equal(got$log_lik[, f], ref$log_lik[, f], tolerance = 1e-12,
                 info = d)
    expect_true(all(is.finite(got$log_lik[, f])), info = d)
    expect_true(all(!is.finite(got$log_lik[, -f])), info = d)
  }
})

test_that("isc_rep is unpacked column-major: (draw, g, r) at g + N_1*(r-1)", {
  ## `isc_rep` is a Stan matrix[N_1, R_med]; a draws-matrix column
  ## is column-major, so (draw, g, r) is at column g + N_1*(r-1).
  ## At R = 1, a wrong index gives no error.
  s <- 4L
  n1 <- 3L
  r <- 2L
  flat <- matrix(seq_len(s * n1 * r), s, n1 * r)
  arr <- array(flat, c(s, n1, r))
  for (g in seq_len(n1)) for (rr in seq_len(r))
    expect_equal(arr[, g, rr], flat[, g + n1 * (rr - 1L)])
})

# ── 5. The estimator ───────────────────────────────────────────────────

test_that("est_psis_int_la_isc reports psis_elpd_fold of the corrected matrix", {
  ## Only the GQ pass needs CmdStan. Its result is the S x N_1
  ## corrected matrix in the memo, so a pre-seeded memo tests all
  ## steps after the GQ pass.
  m <- lb_isc_matrix(S = 800L, n = 73L)
  memo <- memo_new()
  assign("isc_log_lik", m, envir = memo)
  full <- lb_isc_bundle()
  out <- est_psis_int_la_isc(adapter_base(), resolve_model("gcse_bb_group"),
                             full, 12L,
                             METHOD_REGISTRY$psis_int_la_isc$config, 1L,
                             lb_isc_sampling, memo)
  expect_identical(names(out), method_columns("psis_int_la_isc"))
  ref <- psis_elpd_fold(m[, 12L], n_chains = 4L)
  expect_equal(out$elpd_psis_int_la_isc, as.numeric(ref$elpd), tolerance = 1e-12)
  expect_equal(out$mcse_psis_int_la_isc, as.numeric(ref$mcse), tolerance = 1e-12)
  expect_equal(out$k_psis_int_la_isc, as.numeric(ref$k), tolerance = 1e-12)
  ## The bias predictor is the `psis_int_la` construction on the
  ## corrected column: PSIS truncGPD, positive sign (`METHODS.md` §10.4).
  expect_identical(out$bias_jensen_truncgpd_psis_int_la_isc,
                   psis_truncgpd_bias(m[, 12L], 4L))
  expect_true(is.finite(out$bias_jensen_truncgpd_psis_int_la_isc))
  expect_gte(out$bias_jensen_truncgpd_psis_int_la_isc, 0)
  expect_identical(out$la_isc_engine_used, "stan")
  ## The cell-total IJ MCSE, on the corrected matrix and its own PSIS
  ## weights (`METHODS.md` §10.7).
  lo <- suppressWarnings(loo::loo(m, r_eff = 1, save_psis = TRUE))
  expect_true(is.finite(out$mcse_psis_int_la_isc_ij))
  expect_equal(out$mcse_psis_int_la_isc_ij,
               ij_total_mcse(m, lo, n_chains = 4L), tolerance = 1e-12)
  ## It is a per-rep scalar: the same number on every fold row.
  out2 <- est_psis_int_la_isc(adapter_base(), resolve_model("gcse_bb_group"),
                              full, 30L,
                              METHOD_REGISTRY$psis_int_la_isc$config, 1L,
                              lb_isc_sampling, memo)
  expect_identical(out2$mcse_psis_int_la_isc_ij, out$mcse_psis_int_la_isc_ij)
  expect_false(isTRUE(all.equal(out2$elpd_psis_int_la_isc,
                                out$elpd_psis_int_la_isc)))
  ## Scalars, one per column: the fold row must not get a vector.
  expect_true(all(vapply(out, length, integer(1)) == 1L))
})

test_that("the estimator is the harmonised r_eff = 1 convention", {
  ## The PSIS tail length does not depend on an ESS-based `r_eff`.
  ## `psis_elpd_fold()` is `r_eff = 1` for the tail plus an
  ## ESS-corrected MCSE afterwards. AR(1) columns, so `r_eff < 1` and the
  ## correction is visible (iid columns give `r_eff = 1`, where the two
  ## MCSEs coincide by construction).
  set.seed(31L)
  s <- 800L
  n <- 6L
  m <- matrix(0, s, n)
  for (j in seq_len(n)) {
    e <- stats::rnorm(s, 0, 0.4)
    x <- numeric(s)
    x[1L] <- e[1L]
    for (i in 2:s) x[i] <- 0.9 * x[i - 1L] + e[i]
    m[, j] <- -4 - 0.1 * j + x
  }
  memo <- memo_new()
  assign("isc_log_lik", m, envir = memo)
  out <- est_psis_int_la_isc(adapter_base(), resolve_model("bangladesh_group"),
                             lb_isc_bundle(cell = "bangladesh_group"), 5L,
                             list(), 1L, lb_isc_sampling, memo)
  ref <- psis_elpd_fold(m[, 5L], n_chains = 4L)
  expect_equal(out$k_psis_int_la_isc, as.numeric(ref$k), tolerance = 1e-14)
  expect_equal(out$mcse_psis_int_la_isc, as.numeric(ref$mcse),
               tolerance = 1e-12)
  ## The ESS correction has an effect. The default uses the influence
  ## r_eff; the loo variant is exactly `reff_correct_mcse()` with the
  ## likelihood r_eff.
  expect_lt(as.numeric(ref$r_eff), 1)
  expect_gt(out$mcse_psis_int_la_isc, as.numeric(ref$mcse_reff1))
  expect_lt(as.numeric(ref$r_eff_lik), 1)
  expect_equal(out$mcse_psis_int_la_isc_loopkg,
               as.numeric(reff_correct_mcse(ref$mcse_reff1, ref$r_eff_lik)),
               tolerance = 1e-12)
})

test_that("the correction changes the outer weights, unlike a constant shift", {
  ## The Stan engine is necessary: a per-fold constant shift is
  ## PSIS-invariant and cannot move the outer diagnostic (verbagg
  ## k_max stays 1.14). The per-draw correction can move it (0.79).
  la <- lb_isc_matrix(S = 800L, n = 6L, seed = 9L)
  shift <- la + 0.3                          # the R engine's variant
  set.seed(2L)
  perdraw <- la + matrix(stats::rnorm(length(la), 0.3, 0.2), nrow(la))
  run <- function(mat, fold) {
    memo <- memo_new()
    assign("isc_log_lik", mat, envir = memo)
    est_psis_int_la_isc(adapter_base(), resolve_model("gcse_bb_group"),
                        lb_isc_bundle(), fold, list(), 1L, lb_isc_sampling,
                        memo)
  }
  base_k <- psis_elpd_fold(la[, 2L], n_chains = 4L)$k
  expect_equal(run(shift, 2L)$k_psis_int_la_isc, as.numeric(base_k),
               tolerance = 1e-10)
  expect_false(isTRUE(all.equal(run(perdraw, 2L)$k_psis_int_la_isc,
                                as.numeric(base_k), tolerance = 1e-6)))
})

test_that("a fold outside the matrix is an error, not a wrapped index", {
  memo <- memo_new()
  assign("isc_log_lik", lb_isc_matrix(S = 200L, n = 4L), envir = memo)
  expect_error(est_psis_int_la_isc(adapter_base(),
                                   resolve_model("gcse_bb_group"),
                                   lb_isc_bundle(), 9L, list(), 1L,
                                   lb_isc_sampling, memo),
               "outside 1:4")
})

test_that("the GQ pass is computed once per bundle, through the memo", {
  memo <- memo_new()
  n <- 0L
  m <- lb_isc_matrix(S = 200L, n = 5L)
  for (fold in 1:3) {
    got <- memo_get(memo, "isc_log_lik", function() {
      n <<- n + 1L
      m
    })
    expect_identical(dim(got), dim(m))
  }
  expect_identical(n, 1L)
})

# ── 6. The refusals ────────────────────────────────────────────────────

test_that("the estimator refuses a bundle without a fit", {
  ## A stripped fixture (`R/fixtures.R`) has `fit = NULL`, and the GQ
  ## pass needs the CmdStanMCMC object; the message must say so instead of
  ## failing later inside cmdstanr.
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(20L), 10L, 2L))
  full <- fit_bundle(fit = NULL, model = NULL, standata = list(N = 2L),
                     draws = draws, log_lik = NULL,
                     diag = list(init_kind = "random", n_divergent = 0,
                                 n_max_treedepth = 0, min_ebfmi = 1.2),
                     meta = list(cell = "gcse_bb_group", rep_id = 1L,
                                 target = "full", S = 10L, seed = 1L))
  expect_error(est_psis_int_la_isc(adapter_base(),
                                   resolve_model("gcse_bb_group"), full, 1L,
                                   list(), 1L, lb_isc_sampling, memo_new()),
               "fit = NULL")
  ## Same refusal from the GQ side, for a direct caller.
  expect_error(isc_log_lik(adapter_base(), "gcse_bb_group", full),
               "gcse_bb_group_la_isc_gq_ext.stan")
})

test_that("the estimator refuses a cell that has no ISC shell", {
  memo <- memo_new()
  assign("isc_log_lik", lb_isc_matrix(S = 200L, n = 18L), envir = memo)
  expect_error(est_psis_int_la_isc(adapter_base(),
                                   resolve_model("sleep_t_group"),
                                   lb_isc_bundle(cell = "sleep_t_group"), 1L,
                                   list(), 1L, lb_isc_sampling, memo),
               "not available on cell sleep_t_group")
})

test_that("the R engine is refused, not silently substituted", {
  ## The engine is Stan only (`METHODS.md` §8.6), and an unavailable
  ## engine is an error. A silent change of engine gives results under
  ## the wrong label.
  memo <- memo_new()
  assign("isc_log_lik", lb_isc_matrix(S = 200L, n = 73L), envir = memo)
  expect_error(est_psis_int_la_isc(adapter_base(),
                                   resolve_model("gcse_bb_group"),
                                   lb_isc_bundle(), 1L, list(engine = "r"),
                                   1L, lb_isc_sampling, memo),
               "only engine is \"stan\"")
  expect_error(est_psis_int_la_isc(adapter_base(),
                                   resolve_model("gcse_bb_group"),
                                   lb_isc_bundle(), 1L,
                                   list(engine = "r_fallback"), 1L,
                                   lb_isc_sampling, memo),
               "NOT implemented")
})

# ── 7. The three ISC methods on other draws ────────────────────────────
##
## `brute_int_la_isc`, `mixis_int_la_isc` and `mixis_bal_int_la_isc` run
## the same shell on the fold refit and on the two mixture fits. The GQ
## pass needs CmdStan, so these tests inject the bundle and the corrected
## matrix into the memo, as the MixIS and brute-force tests do.

## Put a value in the memo: `memo_get()` stores what `compute` returns.
lb_isc_inject <- function(memo, key, value)
  invisible(memo_get(memo, key, function() value))

## A refit or mixture bundle stub: enough for `.lb_require_fit()` and
## `.lb_n_chains()`, never enough to run Stan.
lb_isc_cv_bundle <- function() list(fit = "live", meta = list(rep_id = 1L))

test_that("the registry carries the three ISC methods beside their siblings", {
  for (id in LB_ISC_CV_METHODS) {
    e <- METHOD_REGISTRY[[id]]
    expect_identical(e$family, "integrated", info = id)
    expect_identical(e$requires_program, "isc", info = id)
    expect_identical(e$fold_kinds, "logo", info = id)
    ## A fold refit splits the rep; a per-rep ISC pass on the mixture
    ## draws keeps one task per rep.
    expect_identical(e$cost,
                     if (identical(id, "brute_int_la_isc")) "slow" else "fast",
                     info = id)
    ## The ISC shells carry the brms data block, and every cell that
    ## declares one is a brms cell.
    expect_identical(e$classes, "brms", info = id)
    ## One ISC configuration for the four ISC methods.
    expect_identical(e$config, METHOD_REGISTRY$psis_int_la_isc$config,
                     info = id)
  }
  expect_identical(METHOD_REGISTRY$brute_int_la_isc$needs, "fold_refit")
  expect_identical(METHOD_REGISTRY$mixis_int_la_isc$needs, "mixture_fit")
  expect_identical(METHOD_REGISTRY$mixis_bal_int_la_isc$needs,
                   "mixture_fit_bal")
  ## The columns are those of the `_int_la` sibling under the new id.
  swap <- function(id, sib) sub(sib, id, method_columns(sib), fixed = TRUE)
  expect_identical(method_columns("brute_int_la_isc"),
                   swap("brute_int_la_isc", "brute_int_la"))
  expect_identical(method_columns("mixis_int_la_isc"),
                   swap("mixis_int_la_isc", "mixis_int_la"))
  expect_identical(method_columns("mixis_bal_int_la_isc"),
                   swap("mixis_bal_int_la_isc", "mixis_bal_int_la"))
})

test_that("the three ISC methods resolve on the ISC cells with a mixture", {
  for (cell in LB_ISC_GROUP_CELLS) {
    hl <- resolve_methods("headline", resolve_model(cell))
    expect_true(all(LB_ISC_CV_METHODS %in% hl), info = cell)
  }
  ## The three `verbagg_m*` cells allow `psis`, `psis_int_la` and
  ## `psis_int_la_isc` only (`methods_supported`), and they declare
  ## `mixis_mode = "none"`.
  for (cell in c("verbagg_m1_group", "verbagg_m2_group", "verbagg_m3_group")) {
    hl <- resolve_methods("headline", resolve_model(cell))
    expect_false(any(LB_ISC_CV_METHODS %in% hl), info = cell)
  }
  for (id in LB_ISC_CV_METHODS) {
    ## A LOGO cell without an ISC shell refuses the named id and drops it
    ## from the keyword.
    err <- tryCatch(resolve_methods(id, resolve_model("sleep_group")),
                    error = conditionMessage)
    expect_match(err, id, fixed = TRUE, info = id)
    expect_match(err, "isc", info = id)
    expect_false(id %in% resolve_methods("headline",
                                         resolve_model("sleep_group")),
                 info = id)
    ## A LOO cell is refused earlier, on `fold_kinds = "logo"`.
    expect_error(resolve_methods(id, resolve_model("sleep")),
                 "not valid on cell", info = id)
  }
})

test_that("the group selector is validated and reaches the standata", {
  expect_identical(.lb_isc_config(list())$isc_group, 0L)
  expect_identical(.lb_isc_config(list(isc_group = 7L))$isc_group, 7L)
  expect_error(.lb_isc_config(list(isc_group = -1L)),
               "config\\$isc_group must be >= 0")
  expect_error(.lb_isc_config(list(isc_group = 1:2)),
               "config\\$isc_group must be a single integer")
  expect_error(.lb_isc_config(list(isc_group = "g")),
               "config\\$isc_group must be a single integer")
  path <- isc_stan_file("verbagg_group")
  base <- lb_isc_base(path)
  base$N_1 <- 316L
  expect_identical(isc_standata("verbagg_group", list(), base)$isc_group, 0L)
  expect_identical(isc_standata("verbagg_group", list(isc_group = 12L),
                                base)$isc_group, 12L)
  expect_identical(isc_standata("verbagg_group", list(isc_group = 316L),
                                base)$isc_group, 316L)
  ## A group above the count is refused here, not after a compile.
  err <- tryCatch(isc_standata("verbagg_group", list(isc_group = 317L), base),
                  error = conditionMessage)
  expect_match(err, "N_1 = 316", fixed = TRUE)
  expect_match(err, "isc_group = 317", fixed = TRUE)
  ## A shell without the selector never receives it, and an active
  ## request is a hard error that names the shell. cmdstanr would drop
  ## the field, and the shell would correct all N_1 groups.
  b1 <- lb_isc_base(isc_stan_file("verbagg_m1_group"))
  expect_false("isc_group" %in% names(isc_standata("verbagg_m1_group",
                                                   list(), b1)))
  err <- tryCatch(isc_standata("verbagg_m1_group", list(isc_group = 3L), b1),
                  error = conditionMessage)
  expect_match(err, "verbagg_m1_group_la_isc_gq_ext.stan", fixed = TRUE)
  expect_match(err, "does NOT declare isc_group", fixed = TRUE)
})

test_that("brute_int_la_isc reads the held-out column of the corrected matrix", {
  spec <- resolve_model("gcse_bb_group")
  ad <- adapter_for("brms")
  nf <- n_folds(spec, ad$load_data(spec))
  f <- 7L
  m <- lb_isc_matrix(S = 200L, n = nf, seed = 41L)
  run <- function(id, key) {
    memo <- memo_new()
    lb_isc_inject(memo, sprintf("fold_refit_%d", f), lb_isc_cv_bundle())
    lb_isc_inject(memo, key, m)
    get(sprintf("est_%s", id), mode = "function")(
      ad, spec, NULL, f, METHOD_REGISTRY[[id]]$config, 1L,
      list(chains = 4L), memo)
  }
  out <- run("brute_int_la_isc", sprintf("isc_log_lik_fold%d", f))
  expect_identical(names(out), method_columns("brute_int_la_isc"))
  expect_equal(out$elpd_brute_int_la_isc,
               matrixStats::logSumExp(m[, f]) - log(200))
  ## Given the same matrix every number is the number of `brute_int_la`:
  ## the two methods differ only in which matrix they read.
  ref <- run("brute_int_la", sprintf("int_gq_fold%d_la", f))
  expect_equal(unname(unlist(out)), unname(unlist(ref)))
  expect_true(all(vapply(out, length, integer(1)) == 1L))
  ## A fold outside the cell is an error and not a wrapped index.
  memo <- memo_new()
  expect_error(est_brute_int_la_isc(ad, spec, NULL, nf + 1L,
                                    METHOD_REGISTRY$brute_int_la_isc$config,
                                    1L, list(chains = 4L), memo),
               sprintf("outside 1:%d", nf))
})

test_that("the MixIS ISC methods are the closed form on the corrected matrix", {
  spec <- resolve_model("gcse_bb_group")
  ad <- adapter_for("brms")
  nf <- n_folds(spec, ad$load_data(spec))
  m <- lb_isc_matrix(S = 200L, n = nf, seed = 77L)
  run <- function(id, fit_key, mat_key, pilot = NULL) {
    memo <- memo_new()
    if (!is.null(pilot)) lb_isc_inject(memo, "psis_pilot_elpd", pilot)
    lb_isc_inject(memo, fit_key, lb_isc_cv_bundle())
    lb_isc_inject(memo, mat_key, m)
    list(out = get(sprintf("est_%s", id), mode = "function")(
           ad, spec, NULL, 4L, METHOD_REGISTRY[[id]]$config, 1L,
           list(chains = 4L), memo),
         memo = memo)
  }
  got <- run("mixis_int_la_isc", "mixture_fit", "isc_log_lik_mix")
  expect_identical(names(got$out), method_columns("mixis_int_la_isc"))
  expect_equal(got$out$elpd_mixis_int_la_isc, .lb_mixis_terms(m, NULL)$elpd[4])
  ## The corrected variant has its own core key, so the Laplace variant
  ## of the same rep is not overwritten by it.
  expect_true(memo_has(got$memo, "mixis_core_int_la_isc"))
  expect_false(memo_has(got$memo, "mixis_core_int_la"))
  ## Given the same matrix every number is the number of `mixis_int_la`.
  ref <- run("mixis_int_la", "mixture_fit", "int_gq_mix_la")
  expect_equal(unname(unlist(got$out)), unname(unlist(ref$out)))
  ## The balanced variant reads the balanced fit, the pilot alpha and its
  ## own memo keys.
  pilot <- seq(-30, -20, length.out = nf)
  bal <- run("mixis_bal_int_la_isc", "mixture_fit_bal", "isc_log_lik_mix_bal",
             pilot)
  expect_identical(names(bal$out), method_columns("mixis_bal_int_la_isc"))
  expect_equal(bal$out$elpd_mixis_bal_int_la_isc,
               .lb_mixis_terms(m, log(.lb_mixis_balanced_alpha(pilot)))$elpd[4])
  expect_true(memo_has(bal$memo, "mixis_core_bal_int_la_isc"))
  bref <- run("mixis_bal_int_la", "mixture_fit_bal", "int_gq_mix_bal_la", pilot)
  expect_equal(unname(unlist(bal$out)), unname(unlist(bref$out)))
})

test_that("the plain integrated MixIS path refuses the ISC mode value", {
  ## `la_isc` is not a mode of the integrate-loo program. Without the
  ## refusal the corrected value would appear under the id of the
  ## uncorrected method.
  expect_identical(LB_MIXIS_INT_ISC, "la_isc")
  expect_error(est_mixis_int_la(adapter_for("brms"), "gcse_bb_group", NULL, 1L,
                                list(mode = "la_isc"), 1L, list(chains = 4L),
                                memo_new()),
               "mixis_int_la_isc", fixed = TRUE)
  expect_error(est_mixis_bal_int_la(adapter_for("brms"), "gcse_bb_group", NULL,
                                    1L, list(mode = "la_isc"), 1L,
                                    list(chains = 4L), memo_new()),
               "mixis_bal_int_la_isc", fixed = TRUE)
})

test_that("the three ISC methods refuse a non-Stan engine and a cell with no shell", {
  for (id in LB_ISC_CV_METHODS) {
    fn <- get(sprintf("est_%s", id), mode = "function")
    err <- tryCatch(fn(adapter_for("brms"), resolve_model("gcse_bb_group"),
                       NULL, 1L, list(engine = "r"), 1L, list(chains = 4L),
                       memo_new()),
                    error = conditionMessage)
    expect_match(err, sprintf("est_%s(gcse_bb_group)", id), fixed = TRUE)
    expect_match(err, "only engine is \"stan\"", fixed = TRUE)
    expect_error(fn(adapter_for("brms"), resolve_model("sleep_group"), NULL, 1L,
                    METHOD_REGISTRY[[id]]$config, 1L, list(chains = 4L),
                    memo_new()),
                 "not available on cell sleep_group", info = id)
  }
})

test_that("the paths that read every column refuse a per-group pass", {
  ## `isc_group > 0` leaves every other column NaN, so the outer PSIS
  ## step and the MixIS closed form would report NA for every other fold.
  cfg <- utils::modifyList(METHOD_REGISTRY$psis_int_la_isc$config,
                           list(isc_group = 4L))
  memo <- memo_new()
  assign("isc_log_lik", lb_isc_matrix(S = 200L, n = 73L), envir = memo)
  err <- tryCatch(est_psis_int_la_isc(adapter_base(),
                                      resolve_model("gcse_bb_group"),
                                      lb_isc_bundle(), 1L, cfg, 1L,
                                      lb_isc_sampling, memo),
                  error = conditionMessage)
  expect_match(err, "est_psis_int_la_isc(gcse_bb_group)", fixed = TRUE)
  expect_match(err, "config$isc_group is 4", fixed = TRUE)
  expect_match(err, "must correct every group", fixed = TRUE)
  for (id in c("mixis_int_la_isc", "mixis_bal_int_la_isc")) {
    e2 <- tryCatch(get(sprintf("est_%s", id), mode = "function")(
                     adapter_for("brms"), resolve_model("gcse_bb_group"), NULL,
                     1L, cfg, 1L, lb_isc_sampling, memo_new()),
                   error = conditionMessage)
    expect_match(e2, sprintf("est_%s(gcse_bb_group)", id), fixed = TRUE,
                 info = id)
    expect_match(e2, "must correct every group", fixed = TRUE, info = id)
  }
  ## `brute_int_la_isc` sets the selector itself, so its registry
  ## configuration carries no group.
  expect_null(METHOD_REGISTRY$brute_int_la_isc$config$isc_group)
})

test_that("brute_int_la_isc refuses a shell without the group selector", {
  ## The `verbagg_m1_group` shell corrects every group, so one fold would
  ## cost 316 groups. The refusal must come before the fold refit.
  spec <- resolve_model("verbagg_m1_group")
  expect_false("isc_group" %in% stan_data_vars(isc_stan_file(spec)))
  memo <- memo_new()
  err <- tryCatch(est_brute_int_la_isc(adapter_for("brms"), spec, NULL, 1L,
                                       METHOD_REGISTRY$brute_int_la_isc$config,
                                       1L, lb_isc_sampling, memo),
                  error = conditionMessage)
  expect_match(err, "est_brute_int_la_isc(verbagg_m1_group)", fixed = TRUE)
  expect_match(err, "does not declare isc_group", fixed = TRUE)
  expect_match(err, "316 groups", fixed = TRUE)
  ## No refit ran.
  expect_false(memo_has(memo, "fold_refit_1"))
})

test_that("the GQ pass receives the group and the seed of its method", {
  ## The compile and the generated-quantities run need CmdStan. These
  ## mocks record the standata and the seed that reach the run, so the
  ## group selector and the seed of each method are checked without it.
  spec <- resolve_model("gcse_bb_group")
  data <- adapter_for("brms")$load_data(spec)
  nf <- n_folds(spec, data)
  base <- lb_isc_base(isc_stan_file(spec))
  base$N_1 <- nf
  ad <- adapter_base(list(
    load_data = function(spec) data,
    standata = function(spec, data, train_idx = NULL) base))
  s <- 8L
  rep_id <- 2L
  samp <- list(chains = 1L)
  bundle <- function()
    list(fit = list(draws = function(variables, format = "matrix")
           matrix(0, s, 1L, dimnames = list(NULL, variables))),
         meta = list(cell = spec$id, rep_id = rep_id))
  ## Two different replicates, so the two debias forms give different
  ## numbers and the difference is the known `(a - b)^2 / 8` at R = 2.
  rep1 <- -3
  rep2 <- -3.4
  gq_draws <- function(variables, format = "matrix") {
    if (identical(variables, "isc_rep"))
      return(matrix(rep(c(rep1, rep2), each = s * nf), s, nf * 2L,
                    dimnames = list(NULL,
                                    sprintf("isc_rep[%d]", seq_len(nf * 2L)))))
    matrix(rep1, s, nf,
           dimnames = list(NULL, sprintf("%s[%d]", variables, seq_len(nf))))
  }
  seen <- NULL
  local_mocked_bindings(
    .lb_isc_compile = function(path, spec, who = "isc_log_lik",
                               bundle_kind = "fit")
      list(generate_quantities = function(fitted_params, data, seed,
                                          parallel_chains = 1L,
                                          sig_figs = NULL, ...) {
        seen <<- list(isc_group = data$isc_group, seed = seed, who = who,
                      bundle_kind = bundle_kind)
        list(draws = gq_draws)
      }))
  ## brute: the held-out group, the seed of that fold's refit, and the
  ## plain replicate mean.
  f <- 5L
  memo <- memo_new()
  lb_isc_inject(memo, sprintf("fold_refit_%d", f), bundle())
  suppressWarnings(est_brute_int_la_isc(
    ad, spec, NULL, f, METHOD_REGISTRY$brute_int_la_isc$config, rep_id, samp,
    memo))
  expect_identical(seen$isc_group, f)
  expect_identical(seen$seed, seed_for(spec, rep_id, f))
  expect_identical(seen$who, "est_brute_int_la_isc")
  expect_identical(seen$bundle_kind, "fold refit")
  m_brute <- get(sprintf("isc_log_lik_fold%d", f), envir = memo)
  expect_identical(attr(m_brute, "isc")$debias, "natural_mean")
  expect_equal(unique(as.numeric(m_brute)),
               log((exp(rep1) + exp(rep2)) / 2), tolerance = 1e-12)
  ## mixis: every group, the seed of the standard mixture fit, and the
  ## log-scale debias.
  seen <- NULL
  memo <- memo_new()
  lb_isc_inject(memo, "mixture_fit", bundle())
  suppressWarnings(est_mixis_int_la_isc(
    ad, spec, NULL, 1L, METHOD_REGISTRY$mixis_int_la_isc$config, rep_id, samp,
    memo))
  expect_identical(seen$isc_group, 0L)
  expect_identical(seen$seed, .lb_mixture_seed(spec, rep_id, FALSE))
  expect_identical(seen$seed, seed_for(spec, rep_id, "mix"))
  expect_identical(seen$who, "est_mixis_int_la_isc")
  expect_identical(seen$bundle_kind, "standard mixture fit")
  m_mix <- get("isc_log_lik_mix", envir = memo)
  expect_identical(attr(m_mix, "isc")$debias, "paired_repvar")
  expect_equal(unique(as.numeric(m_mix) - as.numeric(m_brute)),
               (rep1 - rep2)^2 / 8, tolerance = 1e-12)
  ## mixis_bal: the seed of the balanced fit, which is the standard seed
  ## plus the offset of `.lb_mixture_seed()`, and the same debias.
  seen <- NULL
  memo <- memo_new()
  lb_isc_inject(memo, "psis_pilot_elpd", seq(-30, -20, length.out = nf))
  lb_isc_inject(memo, "mixture_fit_bal", bundle())
  suppressWarnings(est_mixis_bal_int_la_isc(
    ad, spec, NULL, 1L, METHOD_REGISTRY$mixis_bal_int_la_isc$config, rep_id,
    samp, memo))
  expect_identical(seen$isc_group, 0L)
  expect_identical(seen$seed, .lb_mixture_seed(spec, rep_id, TRUE))
  expect_identical(seen$seed, seed_for(spec, rep_id, "mix") + LB_SEED_MIX_BAL)
  expect_identical(seen$who, "est_mixis_bal_int_la_isc")
  expect_identical(seen$bundle_kind, "balanced mixture fit")
  m_bal <- get("isc_log_lik_mix_bal", envir = memo)
  expect_identical(attr(m_bal, "isc")$debias, "paired_repvar")
  expect_equal(as.numeric(m_bal), as.numeric(m_mix), tolerance = 1e-12)
})

test_that("the GQ error messages name the method, the cell and the bundle", {
  ## `est_brute_int_la_isc(gcse_bb_group, fold refit)`: the bundle kind
  ## follows the cell, so the prefix reads as one call.
  spec <- resolve_model("gcse_bb_group")
  cfg <- METHOD_REGISTRY$psis_int_la_isc$config
  no_draws <- list(fit = list(draws = function(...) stop("no such variable")))
  err <- tryCatch(.lb_isc_fitted_params(spec, no_draws, cfg,
                                        "est_brute_int_la_isc", "fold refit"),
                  error = conditionMessage)
  expect_match(err, "est_brute_int_la_isc(gcse_bb_group, fold refit)",
               fixed = TRUE)
  ## The default names `psis_int_la_isc` and its full fit.
  err2 <- tryCatch(.lb_isc_fitted_params(spec, no_draws, cfg),
                   error = conditionMessage)
  expect_match(err2, "est_psis_int_la_isc(gcse_bb_group, full fit)",
               fixed = TRUE)
})

test_that("no estimator stub survives in R/est_stubs.R", {
  ## The `estimate` field of every headline method is a
  ## real function, not a stub.
  for (id in method_ids("estimator")) {
    f <- get(sprintf("est_%s", id), mode = "function")
    expect_true(is.function(f), info = id)
    expect_false(grepl("not ported yet",
                       paste(deparse(body(f)), collapse = " ")), info = id)
  }
})
