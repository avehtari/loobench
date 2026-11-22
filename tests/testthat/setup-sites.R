# ── Built-in site of the suite ──
# `sites/testslurm.R` is a SLURM site that the tests name as "testslurm".
# `LOOBENCH_SITE_DIR` makes it a built-in site for the whole suite.
withr::local_envvar(
  LOOBENCH_SITE_DIR = normalizePath(testthat::test_path("sites"), mustWork = TRUE),
  LB_TEST_SITE_CMDSTAN = NA,
  .local_envir = testthat::teardown_env()
)
