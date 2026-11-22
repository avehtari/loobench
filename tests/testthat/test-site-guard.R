## test-site-guard.R --- the login-node guard: a local sweep whose site
## was not chosen on purpose stops on a machine with `sbatch` outside a
## SLURM job (`.lb_login_node_site_msg()` in R/sweep_cli.R, called first
## in `.lb_run_sweep_args()`). Dry runs only: nothing is fitted.

test_that("the guard fires only for an unchosen local site on a login node", {
  msg <- .lb_login_node_site_msg
  expect_match(msg("local", "default", in_job = FALSE, has_sbatch = TRUE), "login node")
  expect_match(msg("local", "test", in_job = FALSE, has_sbatch = TRUE), "--site local",
               fixed = TRUE)
  for (src in c("flag", "env", "argument"))
    expect_null(msg("local", src, in_job = FALSE, has_sbatch = TRUE))
  expect_null(msg("local", NULL, in_job = FALSE, has_sbatch = TRUE))
  expect_null(msg("testslurm", "default", in_job = FALSE, has_sbatch = TRUE))
  expect_null(msg("local", "default", in_job = TRUE, has_sbatch = TRUE))
  expect_null(msg("local", "default", in_job = FALSE, has_sbatch = FALSE))
})

test_that("the parsers record where the site came from", {
  base <- c("--models", "sleep", "--methods", "psis")
  withr::local_envvar(LOOBENCH_SITE = NA)
  expect_identical(parse_sweep_args(base)$site_source, "default")
  expect_identical(parse_sweep_args(c(base, "--test"))$site_source, "test")
  expect_identical(parse_sweep_args(c(base, "--site", "local"))$site_source, "flag")
  withr::local_envvar(LOOBENCH_SITE = "local")
  expect_identical(parse_sweep_args(base)$site_source, "env")
  expect_identical(plan_sweep("sleep", "psis", smoke = TRUE)$args$site_source, "test")
  expect_identical(plan_sweep("sleep", "psis", smoke = TRUE, site = "local")$args$site_source,
                   "argument")
  expect_identical(plan_sweep("sleep", "psis")$args$site_source, "default")
})

test_that("run_sweep stops on a login node before it writes, also in a dry run", {
  skip_on_os("windows")
  bin <- withr::local_tempdir()
  writeLines(c("#!/bin/sh", "exit 0"), file.path(bin, "sbatch"))
  Sys.chmod(file.path(bin, "sbatch"), "0755")
  withr::local_envvar(PATH = paste(bin, Sys.getenv("PATH"), sep = ":"),
                      SLURM_JOB_ID = NA, LOOBENCH_SITE = NA)
  expect_true(nzchar(Sys.which("sbatch")))
  root <- withr::local_tempdir()
  expect_error(run_sweep("sleep", "psis", smoke = TRUE, root = root, dry_run = TRUE),
               "login node")
  ## The script path: the parser's default site stops the same way.
  args <- parse_sweep_args(c("--models", "sleep", "--methods", "psis", "--test",
                             "--dry-run", "--root", root))
  expect_error(.lb_run_sweep_args(args), "login node")
  expect_length(list.files(root, recursive = TRUE), 0L)
  ## A chosen site continues, and so does a sweep inside a SLURM job.
  capture.output(res <- run_sweep("sleep", "psis", smoke = TRUE, root = root,
                                  site = "local", dry_run = TRUE))
  expect_identical(res$status, "dry run")
  withr::local_envvar(SLURM_JOB_ID = "4242")
  capture.output(res <- run_sweep("sleep", "psis", smoke = TRUE, root = root,
                                  dry_run = TRUE))
  expect_identical(res$status, "dry run")
})
