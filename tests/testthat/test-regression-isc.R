## test-regression-isc.R --- stored-value regression tests for
## `psis_int_la_isc`: `isc_parameters()` (the parameters a
## standalone-GQ run must supply, in order) and `isc_stan_file()` (the
## ISC shell of each cell).
##
## CmdStan matches a standalone-GQ run against the `parameters` block of
## the shell exactly. CmdStan rejects a run with a missing or an extra
## parameter. Each test compares with `_expected/isc.rds`. See
## `helper-regression.R` and `_expected/make_expected.R`.

REG_MODULE <- "isc"

## The six cells whose registry entry declares an ISC shell.
RG_ISC_CELLS <- c("verbagg_group", "verbagg_m1_group", "verbagg_m2_group",
                  "verbagg_m3_group", "gcse_bb_group", "bangladesh_group")

test_that("isc_parameters gives the stored parameter list of each cell", {
  for (id in RG_ISC_CELLS) {
    pars <- isc_parameters(id)
    expect_type(pars, "character")
    expect_regression(pars, REG_MODULE, sprintf("pars_%s", id))
  }
})

test_that("isc_stan_file gives the stored shell of each cell", {
  for (id in RG_ISC_CELLS) {
    path <- isc_stan_file(id)
    expect_true(file.exists(path), info = id)
    expect_regression(basename(path), REG_MODULE, sprintf("stan_%s", id))
  }
})
