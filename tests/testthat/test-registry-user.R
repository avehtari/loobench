## test-registry-user.R --- cells defined outside the package
## (`R/registry_user.R`): `read_cells()`, the `cells` argument, the
## call-scoped registration, the daemon side, and files outside `inst/`.
## (`local_user_project()` and `local_cells()` are in
## `helper-user-project.R`.)

## A cells file in a temporary directory, removed when the test ends.
local_cells_file <- function(lines, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".R", .local_envir = env)
  writeLines(lines, f)
  f
}

## A copy of the built-in `sleep` cell under another id.
SLEEP_COPY <- c(
  'cells <- list(model_entry("mysleep", "brms", "loo", "gaussian",',
  '  "extdata/sleep_brms.rds", "stan/sleep_brms_w.stan",',
  '  resources = RESOURCES_DEFAULT, reference = ref_entry("cvbridge_mm")))')

test_that("read_cells() returns entries and registers nothing", {
  f <- local_cells_file(SLEEP_COPY)
  n0 <- length(MODEL_REGISTRY)
  my <- read_cells(f)
  expect_identical(names(my), "mysleep")
  expect_identical(attr(my, "file"), normalizePath(f))
  expect_identical(my$mysleep$base_dir, normalizePath(dirname(f)))
  expect_identical(my$mysleep$reference$method, "cvbridge_mm")
  expect_identical(my$mysleep$resources, RESOURCES_DEFAULT)
  ## No session state: reading a file does not make its ids known.
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  expect_error(resolve_model("mysleep"), "Unknown model id: mysleep")
  expect_length(MODEL_REGISTRY, n0)
})

test_that("a cell with a function field stays small when it is serialized", {
  ## `p_max` has the file environment as its enclosure, and the sweep
  ## sends the cells to its daemons once per task. The package functions
  ## in that environment carry no source reference (`removeSource()`).
  f <- local_cells_file(sub("reference = ref_entry(\"cvbridge_mm\")",
                            "reference = ref_entry(\"cvbridge_mm\"), p_max = function(y) 1",
                            SLEEP_COPY, fixed = TRUE))
  my <- read_cells(f)
  expect_true(is.function(my$mysleep$p_max))
  expect_lt(length(serialize(my, NULL)), 100000L)
})

test_that("the old field sbatch and the old SBATCH_* names give the new name", {
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           sbatch = RESOURCES_DEFAULT),
               "the field `sbatch` is now `resources`", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           memory = "16G"),
               "unknown field(s) memory", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           int_stan = list()),
               "the field `int_stan` is now `programs`", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           programs = list(mixture = "m.stan")),
               "the program role `mixture` is now `mixis`", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           programs = list(intpsis = "m.stan")),
               "the program role `intpsis` is now `marg`", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           programs = list(mixs = "m.stan")),
               "unknown program role(s) mixs", fixed = TRUE)
  expect_error(model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                           adapter_opts = list(intpsis_data = "d.rds")),
               "adapter_opts$intpsis_data is now adapter_opts$marg_data", fixed = TRUE)
  ## A mixture program implies the separate-program mixture fit.
  e <- model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                   programs = list(mixis = "m.stan"))
  expect_identical(e$adapter_opts$mixis_mode, "separate_stan")
  e2 <- model_entry("x", "brms", "loo", "gaussian", "d.rds", "p.stan",
                    programs = list(mixis = "m.stan"),
                    adapter_opts = list(mixis_mode = "none"))
  expect_identical(e2$adapter_opts$mixis_mode, "none")
  old <- sub("resources = RESOURCES_DEFAULT", "resources = SBATCH_BRMS_SMALL",
             SLEEP_COPY, fixed = TRUE)
  expect_error(read_cells(local_cells_file(old)),
               "SBATCH_BRMS_SMALL is now RESOURCES_DEFAULT", fixed = TRUE)
})

test_that("a cells file that breaks a rule is refused", {
  entry <- 'model_entry("%s", "brms", "loo", "gaussian", "x.rds", "x.stan")'
  bad <- list(
    builtin  = sprintf("cells <- list(%s)", sprintf(entry, "sleep")),
    dup      = c(sprintf("e <- %s", sprintf(entry, "a1")), "cells <- list(e, e)"),
    none     = "x <- 1",
    empty    = "cells <- list()",
    notentry = 'cells <- list(list(id = "a1"))',
    badid    = sprintf("cells <- list(%s)", sprintf(entry, "1a")),
    badname  = sprintf("cells <- list(b = %s)", sprintf(entry, "a1")),
    error    = 'cells <- list(model_entry("a1", "nope", "loo", "gaussian", "x.rds", "x.stan"))',
    ## Package internals are not visible inside the file.
    sandbox  = 'cells <- list(resolve_model("sleep"))')
  pat <- c(builtin = "built-in cells", dup = "duplicate id", none = "assign a list",
           empty = "non-empty list", notentry = "not a model_entry",
           badid = "invalid id", badname = "named 'b'",
           error = "class must be brms or stan", sandbox = "resolve_model")
  for (nm in names(bad)) {
    f <- local_cells_file(bad[[nm]])
    expect_error(read_cells(f), pat[[nm]], info = nm)
  }
  expect_error(read_cells(file.path(tempdir(), "no_such_cells.R")), "not found")
  expect_error(read_cells(c("a", "b")), "one file path")
})

test_that("the cells argument takes ids, entries and lists of them", {
  my <- read_cells(local_cells_file(SLEEP_COPY))
  a <- .lb_cells_arg("sleep")
  expect_identical(a$ids, "sleep")
  expect_length(a$entries, 0L)
  a <- .lb_cells_arg(c("sleep", "sleep_group"))
  expect_identical(a$ids, c("sleep", "sleep_group"))
  a <- .lb_cells_arg(my$mysleep)
  expect_identical(a$ids, "mysleep")
  expect_identical(names(a$entries), "mysleep")
  a <- .lb_cells_arg(list(my$mysleep, "sleep"))
  expect_identical(a$ids, c("mysleep", "sleep"))
  ## A built-in entry passed as an object is its id.
  a <- .lb_cells_arg(MODEL_REGISTRY$sleep)
  expect_identical(a$ids, "sleep")
  expect_length(a$entries, 0L)
  ## An entry made in R gets the working directory as its base.
  e <- model_entry("inline1", "brms", "loo", "gaussian", "d.rds", "s.stan")
  expect_identical(.lb_cells_arg(e)$entries$inline1$base_dir,
                   normalizePath(getwd(), mustWork = FALSE))
  ## Refusals.
  expect_error(.lb_cells_arg(c("sleep", "sleep")), "given twice")
  s2 <- MODEL_REGISTRY$sleep
  s2$notes <- "changed"
  expect_error(.lb_cells_arg(s2), "built-in cells")
  expect_error(.lb_cells_arg(list(1)), "neither a cell id nor a model_entry")
  expect_error(.lb_cells_arg(42), "give cell ids")
})

test_that("the registration is limited to the caller and restored", {
  my <- read_cells(local_cells_file(SLEEP_COPY))
  local({
    local_cells(my)
    expect_identical(resolve_model("mysleep")$id, "mysleep")
    expect_identical(registry_ids(), c(names(MODEL_REGISTRY), "mysleep"))
    expect_false("mysleep" %in% cells_of_class("brms"))
    ## Another entry with the same id in the same call is an error.
    other <- my
    other$mysleep$notes <- "other"
    expect_error(.lb_push_cells(other), "two different model_entry")
  })
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  expect_error(resolve_model("mysleep"), "no model_entry\\(\\) with this id")
})

test_that("a daemon registers the user cells of its task runtime", {
  ## `run_task()` is replaced: the test checks that the task's cell is
  ## resolved on the daemon side, not that a fit runs.
  my <- read_cells(local_cells_file(SLEEP_COPY))
  old <- .lb_user_cells()
  withr::defer(.lb_pop_cells(old))
  testthat::local_mocked_bindings(
    run_task = function(spec, ...) resolve_model(spec)$id)
  task <- list(cell = "mysleep", methods = "psis", rep_id = 1L, fold_set = 1L,
               out_dir = tempdir())
  got <- run_task_on_daemon(task, pkg_dir = ".",
                            runtime = list(S = 400L, cells = my))
  attr(got, "worker_task_wall_sec") <- NULL
  expect_identical(got, "mysleep")
  ## No environment variable carries the cells to SLURM daemons.
  expect_false("LOOBENCH_CELLS" %in% names(.lb_config_exports("testslurm")))
})

test_that("run_sweep.R and build_audit.R read --cells-file before they parse", {
  f <- local_cells_file(SLEEP_COPY)
  old <- .lb_user_cells()
  withr::defer(.lb_pop_cells(old))
  sw <- asNamespace("loobench")
  argv <- c("--cells-file", f, "--models", "mysleep", "--methods", "psis")
  expect_identical(sw$lb_register_cells_arg(c("--models", "sleep")), list())
  invisible(capture.output(uc <- sw$lb_register_cells_arg(argv)))
  expect_identical(names(uc), "mysleep")
  a <- sw$parse_sweep_args(argv)
  expect_identical(a$models, "mysleep")
  expect_identical(a$cells_file, f)
  expect_identical(a$user_cells, list())
  all <- sw$parse_sweep_args(c("--models", "all", "--methods", "psis"))
  expect_true("mysleep" %in% all$models)
  rec <- sw$lb_sweep_user_cell(uc, "mysleep")
  expect_identical(rec$entry$id, "mysleep")
  expect_identical(rec$file, normalizePath(f))
  expect_identical(rec$md5, unname(tools::md5sum(f)))
  expect_null(sw$lb_sweep_user_cell(uc, "sleep"))

  ba <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = ba)
  sys.source(testthat::test_path("..", "..", "exec", "build_audit.R"), envir = ba)
  expect_identical(ba$ba_args(c("--cells-file", f))$cells_file, f)
  ## The cell declares a reference, so the default audit set has it.
  expect_true("mysleep" %in% ba$ba_default_cells())
})

## ── Files outside the package ─────────────────────────────────────────

test_that("relative paths of a user cell resolve against the cells file", {
  proj <- local_user_project()
  local_cells(read_cells(file.path(proj, "cells.R")))
  spec <- resolve_model("mysleep")
  g <- resolve_model("mysleep_group")
  expect_identical(spec$base_dir, proj)
  expect_identical(.lb_cell_path(spec, spec$data),
                   file.path(proj, "data/mysleep.rds"))
  ## Absolute and `~` paths are kept; a built-in cell stays below inst/.
  expect_identical(.lb_cell_path(spec, "/x/y.stan"), "/x/y.stan")
  expect_identical(.lb_cell_path(spec, "~/y.stan"), path.expand("~/y.stan"))
  sl <- resolve_model("sleep")
  expect_null(sl$base_dir)
  expect_identical(.lb_cell_path(sl, sl$data), lb_path(sl$data))

  ad <- adapter_for("brms")
  d <- ad$load_data(spec)
  expect_identical(d, readRDS(lb_path("extdata/sleep_brms.rds")))
  expect_identical(ad$stan_source(spec), file.path(proj, "stan/mysleep_w.stan"))
  expect_identical(ad$stan_source(g, "int"),
                   file.path(proj, "stan/mysleep_intloo.stan"))
  expect_equal(n_folds(spec, d), 144L)
  expect_equal(n_folds(g, d), 18L)
  expect_equal(as.integer(ad$standata(spec, d)$N), 144L)
  expect_identical(mixture_target(spec)$stan_file,
                   file.path(proj, "stan/mysleep_wm.stan"))
  expect_identical(mixture_target(g, alpha = rep(1, 18))$stan_file,
                   file.path(proj, "stan/mysleep_group_wm.stan"))
  expect_identical(integration_resolve(g, "an", "int")$stan,
                   file.path(proj, "stan/mysleep_intloo.stan"))
  ## Method resolution sees the programs of the user cell.
  expect_true(all(c("psis_int_an", "mixis_int_an") %in%
                    resolve_methods("headline", g)))
  ## A missing file names the path that was tried.
  bad <- utils::modifyList(spec, list(data = "data/none.rds"))
  expect_error(ad$load_data(bad), file.path(proj, "data/none.rds"), fixed = TRUE)
})

test_that("an absolute path in a user cell is used as it is", {
  proj <- local_user_project()
  f <- file.path(proj, "abs_cells.R")
  writeLines(sprintf(paste0('cells <- list(model_entry("myabs", "brms", "loo", ',
                            '"gaussian", "%s", "%s"))'),
                     file.path(proj, "data/mysleep.rds"),
                     file.path(proj, "stan/mysleep_w.stan")), f)
  local_cells(read_cells(f))
  ad <- adapter_for("brms")
  expect_equal(n_folds("myabs", ad$load_data("myabs")), 144L)
  expect_identical(ad$stan_source("myabs"), file.path(proj, "stan/mysleep_w.stan"))
})

test_that("a fit of a user cell compiles the program outside the package", {
  ## No sampling here: `compile_model()` is replaced by a stub that
  ## reports the program and the #include directory it was given.
  proj <- local_user_project()
  local_cells(read_cells(file.path(proj, "cells.R")))
  testthat::local_mocked_bindings(
    compile_model = function(stan_file, include_dir = NULL, cache = TRUE)
      stop(sprintf("COMPILE %s | %s", stan_file,
                   if (is.null(include_dir)) "-" else include_dir)))
  ad <- adapter_for("brms")
  g <- resolve_model("mysleep_group")
  samp <- sampling_for(g, 400L)
  expect_error(ad$fit_full(g, 1L, samp),
               sprintf("COMPILE %s", file.path(proj, "stan/mysleep_w.stan")),
               fixed = TRUE)
  ## The balanced mixture compiles a patched copy; its #include
  ## directory is the directory of the user's program.
  expect_error(ad$fit_mixture(g, 1L, samp, ad$load_data(g), alpha = rep(1, 18)),
               sprintf("| %s", file.path(proj, "stan")), fixed = TRUE)
})

test_that("run_sweep.R plans a user cell whose files are outside the package", {
  proj <- local_user_project()
  old <- .lb_user_cells()
  withr::defer(.lb_pop_cells(old))
  sw <- asNamespace("loobench")
  argv <- c("--cells-file", file.path(proj, "cells.R"),
            "--models", "mysleep,mysleep_group", "--methods", "headline", "--test")
  invisible(capture.output(sw$lb_register_cells_arg(argv)))
  p <- sw$.lb_plan_sweep_args(sw$parse_sweep_args(argv))
  expect_equal(p$cells$mysleep$n_folds, 144L)
  expect_equal(p$cells$mysleep_group$n_folds, 18L)
  expect_true("psis_int_an" %in% p$cells$mysleep_group$methods)
})
