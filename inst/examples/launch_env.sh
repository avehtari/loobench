# launch_env.sh --- an example settings file for the tmux launchers.
#
# exec/run_sweep_launch.sh and exec/run_queue_launch.sh source
# `exec/launch_env.sh` of the package tree when it exists (or the file
# in LOOBENCH_LAUNCH_ENV). Copy this file to `exec/launch_env.sh` and
# change the values for your cluster. The `:=` form keeps a value that
# is already set in the environment.

# Shell code that makes `Rscript` available on the login node. Use the
# same R as the `shell_setup` lines of your site file.
: "${LOOBENCH_SHELL_SETUP:=source /etc/profile; module load r cmdstan}"

# The site of the masters: a site file (see inst/examples/site_slurm.R),
# or LOOBENCH_SITE with the name of a built-in site. Set only one of the
# two variables: the launchers stop when both are set.
: "${LOOBENCH_SITE_FILE:=$HOME/loobench_site.R}"

# Optional: a command that checks the cluster state before a launch. It
# is called as `$LOOBENCH_PRECHECK check run_sweep` and exits non-zero
# when a master is already running.
# : "${LOOBENCH_PRECHECK:=$HOME/bin/cluster_check.sh}"

export LOOBENCH_SHELL_SETUP LOOBENCH_SITE_FILE
