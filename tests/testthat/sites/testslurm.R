## testslurm.R --- the built-in SLURM site of the test suite.
##
## `setup-sites.R` puts this directory in `LOOBENCH_SITE_DIR`, so the
## tests can name the site ("testslurm") as a user names a site of a
## cluster. `LB_TEST_SITE_CMDSTAN` selects a CmdStan path; empty leaves
## the choice to cmdstanr. The site makes a per-job temporary directory.
site <- site_entry(
  name = "testslurm",
  shell_setup = c(
    "source /etc/profile",
    "module load r/4.5 cmdstan"),
  cmdstan = Sys.getenv("LB_TEST_SITE_CMDSTAN", ""),
  tmpdir = "/tmp/${USER}_${SLURM_JOB_ID}")
