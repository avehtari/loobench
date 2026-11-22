## test-config.R --- lb_config() and lb_load_dev_deps().

test_that("lb_load_dev_deps loads each checkout without exporting its imports", {
  ## With the load_all() default, the imports of a checkout go on the
  ## search path, where they can mask base functions in the exec scripts.
  root <- withr::local_tempdir()
  for (nm in c("post", "iw")) {
    dir.create(file.path(root, nm))
    writeLines("Package: x", file.path(root, nm, "DESCRIPTION"))
  }
  withr::local_envvar(POSTERIOR_DIR = file.path(root, "post"),
                      IWMM_DIR = file.path(root, "iw"))
  calls <- list()
  testthat::local_mocked_bindings(
    load_all = function(path, ...) {
      calls[[length(calls) + 1L]] <<- c(list(path = path), list(...))
      invisible(NULL)
    },
    .package = "devtools")
  loaded <- lb_load_dev_deps()
  expect_identical(loaded, c(posterior = TRUE, iwmm = TRUE))
  expect_length(calls, 2L)
  for (cl in calls) {
    expect_false(isTRUE(cl$export_imports))
    expect_identical(cl$export_imports, FALSE)
    expect_true(isTRUE(cl$quiet))
  }
  expect_identical(vapply(calls, `[[`, character(1), "path"),
                   file.path(root, c("post", "iw")))
  ## A checkout path that does not exist is skipped.
  withr::local_envvar(IWMM_DIR = file.path(root, "no_such_dir"))
  calls <- list()
  expect_identical(lb_load_dev_deps(), c(posterior = TRUE, iwmm = FALSE))
  expect_length(calls, 1L)
})

test_that("without POSTERIOR_DIR and IWMM_DIR no checkout is loaded", {
  withr::local_envvar(POSTERIOR_DIR = NA, IWMM_DIR = NA)
  cfg <- lb_config()
  expect_identical(cfg$posterior_dir, "")
  expect_identical(cfg$iwmm_dir, "")
  calls <- 0L
  testthat::local_mocked_bindings(
    load_all = function(path, ...) {
      calls <<- calls + 1L
      invisible(NULL)
    },
    .package = "devtools")
  expect_identical(lb_load_dev_deps(), c(posterior = FALSE, iwmm = FALSE))
  expect_identical(calls, 0L)
  expect_identical(unname(.lb_dev_dep_sources(cfg)), c(NA_character_, NA_character_))
})

test_that(".lb_dev_dep_sources reads the deploy stamp, else unknown or NA", {
  root <- withr::local_tempdir()
  for (nm in c("stamped", "plain")) {
    dir.create(file.path(root, nm))
    writeLines("Package: x", file.path(root, nm, "DESCRIPTION"))
  }
  writeLines("e53ea0f06081", file.path(root, "stamped", ".lb_source_sha"))
  cfg <- list(posterior_dir = file.path(root, "stamped"),
              iwmm_dir = file.path(root, "plain"))
  expect_identical(.lb_dev_dep_sources(cfg),
                   c(posterior = "e53ea0f06081", iwmm = "unknown"))
  cfg$iwmm_dir <- file.path(root, "no_such_dir")
  expect_identical(.lb_dev_dep_sources(cfg)[["iwmm"]], NA_character_)
})

test_that(".lb_dev_dep_sources reports the git HEAD and a dirty tree", {
  skip_if(!nzchar(Sys.which("git")), "git is not available")
  d <- withr::local_tempdir()
  writeLines("Package: x", file.path(d, "DESCRIPTION"))
  git <- function(...)
    suppressWarnings(system2("git", c("-C", shQuote(d), ...), stdout = TRUE, stderr = TRUE))
  git("init", "-q")
  git("add", "DESCRIPTION")
  git("-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false",
      "commit", "-q", "-m", "x")
  sha <- git("rev-parse", "--short=12", "HEAD")
  expect_match(sha, "^[0-9a-f]{12}$")
  cfg <- list(posterior_dir = d, iwmm_dir = d)
  expect_identical(.lb_dev_dep_sources(cfg)[["iwmm"]], sha)
  writeLines("Package: y", file.path(d, "DESCRIPTION"))
  expect_identical(.lb_dev_dep_sources(cfg)[["iwmm"]], paste0(sha, "-dirty"))
  ## a deployed copy can hold a stale .git: the deploy stamp has priority
  writeLines("feedface0123", file.path(d, ".lb_source_sha"))
  expect_identical(.lb_dev_dep_sources(cfg)[["iwmm"]], "feedface0123")
})

test_that("the resume checks use the one rep-output pattern", {
  ## One pattern for every resume check (`lb_dev_dep_conflict()`,
  ## `lb_mm_tail_conflict()`, `lb_user_method_conflict()`,
  ## `lb_sampler_conflict()`). The IJ sidecar is not rep output: a
  ## directory that holds it alone holds no result.
  hit <- function(x) grepl(LB_REP_OUTPUT_PATTERN, x)
  expect_true(hit("sleep_rep001.rds"))
  expect_true(hit("sleep_rep0001.rds"))
  expect_true(hit("sleep_rep001_folds"))
  expect_false(hit("sleep_rep001_ij.rds"))
  expect_false(hit("_sweep_manifest.json"))
  ## Every check reads the constant and holds no copy of it.
  src <- unlist(lapply(c("config.R", "sweep_cli.R", "sweep_sampler.R"),
                       function(f) readLines(testthat::test_path("..", "..", "R", f),
                                             warn = FALSE)))
  expect_length(grep("_rep\\[0-9\\]\\+\\(", src, value = TRUE), 1L)
})

test_that("lb_config reads the daemon log directory", {
  withr::local_envvar(LOOBENCH_DAEMON_LOG_DIR = "")
  expect_identical(lb_config()$daemon_log_dir, "")
  withr::local_envvar(LOOBENCH_DAEMON_LOG_DIR = NA)
  expect_identical(lb_config()$daemon_log_dir, "logs/daemons")
})
