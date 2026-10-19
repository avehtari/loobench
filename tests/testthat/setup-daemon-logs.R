# ── Daemon log directory for the suite ──
# `cluster_config_for()` creates `<daemon_log_dir>/<job_name>/` for the
# SLURM sites. The default, `logs/daemons`, is relative to the working
# directory, so every test that builds a Cluster or Cluster config would
# create directories in the source tree. Set it to a session
# temporary directory instead; the tests of the log path pass their own
# `log_dir`.
withr::local_envvar(
  LOOBENCH_DAEMON_LOG_DIR = file.path(tempdir(), "lb_daemon_logs"),
  .local_envir = testthat::teardown_env()
)
