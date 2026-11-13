## test-gq-path.R --- class brms: the log-likelihood from the generated
## quantities (any brms family), and the cell field `p_max`. Nothing
## here compiles or fits a model.

EXAMPLE <- lb_path("examples", "myproject")

test_that("the path rule: the table families use the R rebuild, others the generated quantities", {
  expect_false(.lb_brms_gq_family(list(), "gaussian"))
  expect_true(.lb_brms_gq_family(list(), "lognormal"))
  expect_true(.lb_brms_gq_family(list(log_lik = "gq"), "gaussian"))
  expect_false(.lb_brms_gq_family(list(log_lik = "r"), "lognormal"))
  ## voice has a hand-coded program; `log_lik_upars` must not match `log_lik`.
  expect_false(.lb_brms_gq_family(list(uses_brms = FALSE, log_lik_upars = "x"), "x"))
  expect_false(.lb_brms_gq_family(list(log_lik_upars = "bernoulli_logit_beta"), "gaussian"))
  expect_false(.lb_brms_gq_path(resolve_model("sleep"),
                                readRDS(lb_path("extdata", "sleep_brms.rds"))))
})

test_that("the copy of the likelihood goes into log_lik in the generated quantities", {
  f <- file.path(EXAMPLE, "stan", "co2ln_w.stan")
  src <- readLines(f)
  out <- .lb_loglik_stan_source(f)
  g_src <- grep("^generated quantities", src)
  g_out <- grep("^generated quantities", out)
  ## Everything before the generated quantities is unchanged.
  expect_identical(out[seq_len(g_out)], src[seq_len(g_src)])
  gq <- out[seq(g_out, length(out))]
  expect_true(any(grepl("^\\s*vector\\[N\\] log_lik;", gq)))
  expect_true(any(grepl("log_lik[n] = (lognormal_lpdf(Y[n] | mu[n], sigma));", gq,
                        fixed = TRUE)))
  expect_false(any(grepl("target", gq)))
  ## A program with `log_lik` in its generated quantities is not changed.
  v <- lb_path("stan", "voice_horseshoe_w.stan")
  expect_identical(.lb_loglik_stan_source(v), readLines(v))
})

test_that("a program that cannot be copied is refused with the reason", {
  src <- readLines(file.path(EXAMPLE, "stan", "co2ln_w.stan"))
  p <- withr::local_tempfile(fileext = ".stan")
  w <- function(x) { writeLines(x, p); p }
  expect_error(.lb_loglik_stan_source(w(sub("lognormal_lpdf", "lognormal_lupdf", src))),
               "unnormalized densities")
  expect_error(.lb_loglik_stan_source(w(sub("weights[n] * (", "(", src, fixed = TRUE))),
               "not of the form")
  expect_error(.lb_loglik_stan_source(w(sub("if (!prior_only) {", "{", src, fixed = TRUE))),
               "prior_only")
})

test_that("on the generated-quantities path the adapter fits the copy with 18 digits", {
  local_cells(read_cells(file.path(EXAMPLE, "cells.R")))
  ad <- adapter_for("brms")
  s <- resolve_model("co2_lognormal_group")
  d <- ad$load_data(s)
  src <- ad$stan_source(s, "base", d)
  expect_match(basename(src), "^bll_co2ln_w[.]stan$")
  expect_identical(attr(src, "lb_include_dir"), dirname(.lb_cell_path(s, s$stan)))
  expect_identical(ad$fit_sampling(s, list(), d)$sig_figs, 18L)
  expect_identical(ad$fit_sampling(s, list(sig_figs = 12L), d)$sig_figs, 12L)
  ## A table family keeps the base program and the sampler arguments.
  g <- resolve_model("co2_group")
  dg <- ad$load_data(g)
  expect_identical(as.character(ad$stan_source(g, "base", dg)), .lb_cell_path(g, g$stan))
  expect_null(ad$fit_sampling(g, list(), dg)$sig_figs)
})

test_that("check_cell: on the generated-quantities path the mixture program must emit log_lik", {
  proj <- withr::local_tempdir()
  file.copy(list.files(EXAMPLE, full.names = TRUE), proj, recursive = TRUE)
  my <- read_cells(file.path(proj, "cells.R"))
  s <- my$co2_lognormal_group
  src <- readLines(file.path(proj, "stan", "co2ln_group_wm.stan"))
  writeLines(c(src[seq_len(grep("^generated quantities", src) - 1L)],
               "generated quantities {", "}"),
             file.path(proj, "stan", "nogq_wm.stan"))
  s$programs$mixis <- "stan/nogq_wm.stan"
  r <- check_cell(s)
  row <- r$checks[r$checks$check == "programs", ]
  expect_identical(row$status, "fail")
  expect_match(row$message, "declares no `log_lik` in its generated quantities",
               fixed = TRUE)
})

test_that("the cell field p_max gives the bound, multiplied over a group", {
  expect_error(model_entry("t", "stan", "loo", "poisson", "d.rds", "s.stan", p_max = 2),
               "p_max must be a function")
  expect_error(model_entry("t", "brms", "loo", "poisson", "d.rds", "s.stan",
                           adapter_opts = list(log_lik = "x")),
               "must be \"gq\" or \"r\"", fixed = TRUE)
  e <- model_entry("t", "stan", "loo", "poisson", "d.rds", "s.stan",
                   p_max = function(y) if (y == 0) 1 else stats::dpois(y, y))
  expect_equal(.lb_cell_p_max(e, c(0, 2, 3), c(2L, 3L)),
               stats::dpois(2, 2) * stats::dpois(3, 3))
  expect_null(.lb_cell_p_max(model_entry("t", "stan", "loo", "poisson", "d.rds", "s.stan"),
                             1, 1L))
  bad <- model_entry("t", "stan", "loo", "poisson", "d.rds", "s.stan",
                     p_max = function(y) NA_real_)
  expect_identical(.lb_cell_p_max(bad, 1, 1L), Inf)
  ## The built-in entries carry no p_max field.
  expect_false("p_max" %in% names(resolve_model("sleep")))
})

test_that("model_entry() rejects the field y_max and names p_max", {
  expect_error(model_entry("t", "stan", "loo", "poisson", "d.rds", "s.stan",
                           y_max = function(y) 1),
               "the model-entry field `y_max` is named `p_max`", fixed = TRUE)
})
