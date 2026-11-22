## site_slurm.R --- an example site file for a SLURM cluster.
##
## Copy this file, change the values for your cluster, and give the
## copy to a sweep: `--site-file site.R` for `exec/run_sweep.R`, or
## `site = read_site("site.R")` for `run_sweep()`. The file must assign
## a `site_entry()` result to `site`. It runs with the base R functions
## and `site_entry()` only (see `?read_site`).
##
## A site file can take values from the environment with `Sys.getenv()`.
## Here `MY_CLUSTER_CMDSTAN` selects a CmdStan build; an empty value
## leaves the choice to cmdstanr.
##
## The master and the daemons must load the same R and the same R
## packages. Use the same `shell_setup` lines for the shell that starts
## the master (for example `LOOBENCH_SHELL_SETUP` of
## `exec/run_sweep_launch.sh`).
site <- site_entry(
  name = "mycluster",
  shell_setup = c(
    "source /etc/profile",
    "module load r cmdstan"),
  account = Sys.getenv("MY_CLUSTER_ACCOUNT", ""),
  partition = "",
  extra_sbatch = character(0),
  cmdstan = Sys.getenv("MY_CLUSTER_CMDSTAN", ""),
  ## A per-job temporary directory, for a cluster where SLURM does not
  ## give one. The daemons write cache files there.
  tmpdir = "/tmp/${USER}_${SLURM_JOB_ID}")
