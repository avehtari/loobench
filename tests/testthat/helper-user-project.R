## helper-user-project.R --- a user project and call-scoped user cells for
## the tests of `R/registry_user.R` (`test-registry-user.R`) and of
## `check_cell()` (`test-check-cell.R`).

## A user project in a temporary directory: copies of the sleep data and
## Stan programs under new names, and a cells file `cells.R` with
## relative paths for a LOO cell (`mysleep`) and a LOGO cell
## (`mysleep_group`). Returns the absolute project directory.
local_user_project <- function(env = parent.frame()) {
  proj <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(proj, "data"))
  dir.create(file.path(proj, "stan"))
  cp <- function(from, to)
    stopifnot(file.copy(lb_path(from), file.path(proj, to)))
  cp("extdata/sleep_brms.rds", "data/mysleep.rds")
  cp("stan/sleep_brms_w.stan", "stan/mysleep_w.stan")
  cp("stan/sleep_brms_wm.stan", "stan/mysleep_wm.stan")
  cp("stan/sleep_group_wm.stan", "stan/mysleep_group_wm.stan")
  cp("stan/sleep_brms_integrate_loo.stan", "stan/mysleep_intloo.stan")
  writeLines(c(
    'cells <- list(',
    '  model_entry("mysleep", "brms", "loo", "gaussian", "data/mysleep.rds",',
    '    "stan/mysleep_w.stan", programs = list(mixis = "stan/mysleep_wm.stan"),',
    '    adapter_opts = list(mixis_mode = "separate_stan")),',
    '  model_entry("mysleep_group", "brms", "logo", "gaussian", "data/mysleep.rds",',
    '    "stan/mysleep_w.stan", group_col = "Subject", integration = "an",',
    '    programs = list(mixis = "stan/mysleep_group_wm.stan",',
    '                    int = "stan/mysleep_intloo.stan"),',
    '    adapter_opts = list(mixis_mode = "separate_stan")))'),
    file.path(proj, "cells.R"))
  normalizePath(proj)
}

## Register user entries (for example `read_cells(f)`) for the rest of
## the calling test, as a public function does for the rest of its call.
## The previous state is restored when the test ends.
local_cells <- function(entries, env = parent.frame()) {
  old <- .lb_push_cells(entries)
  withr::defer(.lb_pop_cells(old), envir = env)
  invisible(entries)
}
