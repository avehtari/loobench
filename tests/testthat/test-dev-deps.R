## test-dev-deps.R --- the development checkouts that a method declares
## (`dev_deps` in the method registry) and the resume check that keeps
## one commit of each of them in one sweep directory
## (`lb_dev_dep_conflict()`, `R/config.R`).

## A directory that holds one done rep and a manifest with `dev_deps`.
dir_with_output <- function(dev_deps = NULL) {
  d <- withr::local_tempdir(.local_envir = parent.frame())
  saveRDS(data.frame(fold = 1L), file.path(d, "sleep_rep001.rds"))
  m <- list(cells = "sleep")
  if (!is.null(dev_deps)) m$dev_deps <- dev_deps
  jsonlite::write_json(m, file.path(d, "_sweep_manifest.json"), auto_unbox = TRUE,
                       null = "null", na = "null")
  d
}

CURRENT <- c(posterior = "acf2447d91b5", bridgesampling = "a0217abd1f98",
             iwmm = "e53ea0f06081")

test_that("brute_mm declares iwmm; a composite inherits it", {
  expect_identical(METHOD_REGISTRY$brute_mm$dev_deps, "iwmm")
  expect_identical(.lb_methods_dev_deps("brute_mm"), "iwmm")
  expect_identical(.lb_methods_dev_deps("brute_mm"), "iwmm")
  expect_length(.lb_methods_dev_deps(c("psis", "brute")), 0L)
  expect_length(.lb_methods_dev_deps("no_such_method"), 0L)
  expect_error(method_entry("demo", family = "psis", estimate = est_ref("demo"),
                            columns = "elpd_demo", dev_deps = "loo"),
               "`dev_deps` must be a subset")
})

test_that("a checkout that no method declares does not stop a resume", {
  ## Older manifests also record a `bridgesampling` checkout; no method
  ## declares it, so another commit there is not a conflict.
  d <- dir_with_output(list(posterior = "acf2447d91b5", bridgesampling = "000000000000",
                            iwmm = "e53ea0f06081"))
  r <- lb_dev_dep_conflict(d, "sleep", "brute_mm", CURRENT)
  expect_null(r$error)
  expect_false("bridgesampling" %in% METHOD_DEV_DEPS)
})

test_that("another iwmm commit in the existing output is an error", {
  d <- dir_with_output(list(posterior = "acf2447d91b5", iwmm = "696ae0000000"))
  r <- lb_dev_dep_conflict(d, "sleep", "brute_mm", CURRENT)
  expect_match(r$error, "iwmm 696ae0000000 -> e53ea0f06081", fixed = TRUE)
  expect_match(r$error, "use another tag", fixed = TRUE)
  expect_null(r$warning)
})

test_that("the same commit, a method without iwmm, or no output pass", {
  d <- dir_with_output(as.list(CURRENT))
  expect_null(lb_dev_dep_conflict(d, "sleep", "brute_mm", CURRENT)$error)
  d2 <- dir_with_output(list(iwmm = "696ae0000000"))
  expect_null(lb_dev_dep_conflict(d2, "sleep", c("psis", "brute"),
                                  CURRENT)$error)
  empty <- withr::local_tempdir()
  expect_null(lb_dev_dep_conflict(empty, "sleep", "brute_mm", CURRENT)$error)
  expect_null(lb_dev_dep_conflict(file.path(empty, "no_such_dir"), "sleep",
                                  "brute_mm", CURRENT)$error)
})

test_that("a manifest without dev_deps gives a warning, not an error", {
  d <- dir_with_output(NULL)
  r <- lb_dev_dep_conflict(d, "sleep", "brute_mm", CURRENT)
  expect_null(r$error)
  expect_match(r$warning, "records no commit of iwmm", fixed = TRUE)
})

test_that("a dirty checkout counts as another commit", {
  d <- dir_with_output(list(iwmm = "e53ea0f06081"))
  cur <- CURRENT
  cur[["iwmm"]] <- "e53ea0f06081-dirty"
  expect_match(lb_dev_dep_conflict(d, "sleep", "brute_mm", cur)$error,
               "e53ea0f06081 -> e53ea0f06081-dirty", fixed = TRUE)
})

test_that("a dry run stops before it writes when the iwmm commit differs", {
  root <- withr::local_tempdir()
  iw <- withr::local_tempdir()
  writeLines("Package: iwmm", file.path(iw, "DESCRIPTION"))
  writeLines("feedfacefeed", file.path(iw, ".lb_source_sha"))
  withr::local_envvar(IWMM_DIR = iw)
  out_dir <- resume_dir_for(resolve_model("sleep"), 400, "", root = root)
  dir.create(out_dir, recursive = TRUE)
  saveRDS(data.frame(fold = 1L), file.path(out_dir, "sleep_rep001.rds"))
  ## The sampler record of the launch, so the dev-dep check is the
  ## first one that fires (`sleep` runs at 18 significant digits, and a
  ## manifest without the record reads as the CmdStan default).
  jsonlite::write_json(list(cells = "sleep", dev_deps = list(iwmm = "0000deadbeef"),
                            sampler = sampling_for("sleep", 400L)),
                       file.path(out_dir, "_sweep_manifest.json"), auto_unbox = TRUE)
  before <- readLines(file.path(out_dir, "_sweep_manifest.json"))

  a <- parse_sweep_args(c("--models", "sleep", "--methods", "brute_mm",
                          "--S", "400", "--reps", "2", "--allow-reduced-reps",
                          "--site", "local", "--root", root, "--dry-run"))
  out <- capture.output(
    err <- tryCatch(.lb_run_sweep_args(a, pkg_dir = "."), error = function(e) e))
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "another commit of a development checkout",
               fixed = TRUE)
  expect_true(any(grepl("ERROR dev_deps: .*iwmm 0000deadbeef -> feedfacefeed", out)))
  expect_identical(readLines(file.path(out_dir, "_sweep_manifest.json")), before)
})
