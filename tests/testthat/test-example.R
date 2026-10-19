## test-example.R --- the worked example project `inst/examples/myproject`,
## without CmdStan: the files, the cells file, the static cell checks, the
## plan, a dry run and the file builder. The run with fits (compile,
## short fits, smoke sweep, short reference, audit) needs CmdStan and a
## cluster, and is not part of this suite.

EXAMPLE <- lb_path("examples", "myproject")
INST <- dirname(dirname(EXAMPLE))

## md5 of every file below `inst/`, named by relative path.
inst_md5 <- function() {
  f <- list.files(INST, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(INST, f))), f)
}

test_that("the example project reads, checks and plans without a fit", {
  before <- inst_md5()
  files <- c("cells.R", "make_files.R", "data/cars.rds", "data/co2.rds",
             "data/co2_stan.rds", "data/co2_lognormal.rds",
             "stan/cars_w.stan", "stan/cars_wm.stan", "stan/co2_w.stan",
             "stan/co2_group_wm.stan", "stan/co2_intloo.stan",
             "stan/co2s_w.stan", "stan/co2s_group_wm.stan", "stan/co2s_intloo.stan",
             "stan/co2ln_w.stan", "stan/co2ln_group_wm.stan")
  expect_true(all(file.exists(file.path(EXAMPLE, files))))

  my <- read_cells(file.path(EXAMPLE, "cells.R"))
  expect_identical(names(my), c("cars_lm", "co2_group", "co2_stan_group",
                                "co2_lognormal_group"))

  ## The static checks: entries, files, data, program declarations.
  r <- check_cell(my)
  s <- summary(r)
  expect_true(all(s$ok))
  expect_identical(as.integer(s$n_fail), c(0L, 0L, 0L, 0L))
  expect_identical(as.integer(s$n_warn), c(0L, 0L, 0L, 0L))
  ## lognormal is not in the R log-likelihood table: generated quantities.
  expect_match(r$co2_lognormal_group$checks$message[
    r$co2_lognormal_group$checks$check == "data"], "log_lik from generated quantities",
    fixed = TRUE)
  for (id in c("co2_group", "co2_stan_group")) {
    m <- r[[id]]$methods
    expect_true(all(c("mixis_bal", "psis_int_an", "mixis_bal_int_an") %in%
                      m$method[m$available]), info = id)
  }

  pl <- as.data.frame(plan_sweep(my, methods = "headline", smoke = TRUE))
  expect_identical(pl$folds, c(50L, 12L, 12L, 12L))
  expect_identical(lengths(strsplit(pl$methods, ",")), c(8L, 13L, 13L, 8L))

  root <- withr::local_tempdir()
  capture.output(res <- run_sweep(my, methods = "headline", smoke = TRUE,
                                  site = "local", root = root, dry_run = TRUE))
  expect_identical(res$exit_status, 0L)
  for (id in names(my)) {
    mf <- jsonlite::read_json(file.path(res$cells$dir[res$cells$cell == id],
                                        "_sweep_manifest.json"))
    expect_identical(mf$user_cell$entry$id, id)
  }
  ## No state stays behind, and nothing above wrote into the package.
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  expect_identical(inst_md5(), before)
})

test_that("make_files.R rebuilds the shipped data files", {
  skip_if_not_installed("brms")
  out <- withr::local_tempdir()
  e <- new.env()
  sys.source(file.path(EXAMPLE, "make_files.R"), envir = e)
  e$make_example_files(out)
  for (f in c("data/cars.rds", "data/co2.rds", "data/co2_stan.rds",
              "data/co2_lognormal.rds"))
    expect_identical(readRDS(file.path(out, f)), readRDS(file.path(EXAMPLE, f)), info = f)
  ## The brms programs name the brms version in their first line; compare
  ## the code only when the versions agree.
  for (f in c("co2_w.stan", "co2ln_w.stan")) {
    shipped <- readLines(file.path(EXAMPLE, "stan", f))
    built <- readLines(file.path(out, "stan", f))
    expect_match(built[1L], "brms", fixed = TRUE)
    if (identical(shipped[1L], built[1L])) expect_identical(built, shipped, info = f)
  }
})
