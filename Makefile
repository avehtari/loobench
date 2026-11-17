# loobench --- developer Makefile (deploy, test, smoke, fetch)
#
# Settings (override on the command line or in the environment):
#   CLUSTER_DIR      package root on Cluster, relative to $HOME (proj/loobench)
#   REFS_ROOT       results root, default refs_loobench
#   SCRATCH_BASE    scratch tree on Cluster, default /scratch/$USER/loobench
# Job submission goes through an external deploy-and-submit script; set
# DEPLOY_SUBMIT to its path. Do not write a separate rsync + sbatch pair:
# the script deploys, verifies and submits in one ordered step. The package
# tree itself is synced by `deploy`, which verifies every deployed file
# by md5 before anything is submitted.
#
# ── Storage layout on Cluster (/home space, /scratch inodes) ──────────
#
# /home is 20 GB and is backed up. It holds code and master logs.
# /scratch/$USER is 200+ GB and holds all calculation data.
#
#   ~/$(CLUSTER_DIR)/              code, deployed by `make deploy`
#   ~/$(CLUSTER_DIR)/logs/         master logs, on /home. A sweep writes
#                                 a few MB of text. The log stays after
#                                 the sweep to explain it, so it is on
#                                 the backed-up filesystem.
#   $LOOBENCH_DAEMON_LOG_DIR/<job_name>/<jobid>.out
#                                 stdout + stderr of each SLURM daemon
#                                 (R/cluster.R .lb_daemon_log_path());
#                                 default ~/$(CLUSTER_DIR)/logs/daemons.
#                                 One file per daemon; a large sweep
#                                 has 2000-4000 files and up to about
#                                 700 MB. Set the variable in
#                                 ~/.zshenv (the ssh commands run a
#                                 non-interactive zsh) to a directory
#                                 on /scratch/$USER; then the logs
#                                 do not count against the /home quota.
#                                 Delete old ones with
#                                 `make prune-daemon-logs`.
#   ~/$(CLUSTER_DIR)/$(REFS_ROOT)  symlink to $(SCRATCH_BASE)/$(REFS_ROOT)
#
# `make setup-remote` creates the scratch directory and the symlink. It
# is a one-time step per cluster account; run it before the first sweep.
# Two quotas apply, and they look identical at the R level ("cannot open
# the connection" + a "Disk quota exceeded" warning):
#
#   * /home space: per-rep and per-fold files under ~/ fill it. The
#     symlink keeps these files off /home.
#   * /scratch inodes: a quota of ~1 M files, often mostly used by
#     other work. One fold checkpoint is one inode. The largest cells
#     write 1000 folds x 100 reps, so `exec/run_sweep.R` assembles each
#     rep and deletes its `_folds/` directory during the sweep.
#     Daemon logs on /scratch use one inode per daemon job;
#     `make prune-daemon-logs` removes the old ones.
#     Check both dimensions before a launch:
#       ssh $(CLUSTER) 'quota -s; lfs quota -u $$USER /scratch'
#
# `make deploy` never deletes the symlink. Its rsync is
# `--delete $(DEPLOY_EXCLUDES)`, and $(DEPLOY_EXCLUDES) contains
# `--exclude $(REFS_ROOT)`. An rsync exclude is also a receiver-side
# protect rule, so --delete skips excluded paths. Only
# `--delete-excluded` would remove them; this Makefile does not use it.
# Verify with `make -n deploy` and read the flags.

CLUSTER        ?= login.cluster.example
CLUSTER_DIR     ?= proj/loobench
REFS_ROOT      ?= refs_loobench
# The remote shell expands `$$USER` and `$$HOME`, so these two work
# for any account without a local lookup.
SCRATCH_BASE   ?= /scratch/$$USER/loobench
SCRATCH_REFS    = $(SCRATCH_BASE)/$(REFS_ROOT)
REMOTE_REFS     = $$HOME/$(CLUSTER_DIR)/$(REFS_ROOT)
## The deploy-and-submit script (from the cluster-mirai skill); on the
## PATH by default. A local, untracked `mk/local.mk` can set another path.
DEPLOY_SUBMIT  ?= cluster_deploy_submit.sh
CELL           ?= sleep
# CMDSTAN: optional path to a CmdStan build on Cluster, forwarded to the job
# environment (cmdstanr reads it). psis_int_la_isc needs the patched
# /scratch/$USER/cmdstan-laisc build (laplace_latent_solve_tol);
# check the stanc binary before use: strings $CMDSTAN/bin/stanc | grep -qx laplace_latent_solve_tol
CMDSTAN        ?=
COMMA          := ,
S              ?= 400

# FOLDS: number of folds of a smoke-test or probe job.
FOLDS          ?= 3
# `sbatch --export=ALL,K=V,K2=V2` splits its value on commas, so a comma
# inside a list value would be read as the start of another variable.
# List values are sent with `+` instead.
comma          := ,

# Estimator smoke test (`smoke-est`, `smoke-est-wait`, `smoke-est-log`).
# METHODS is a `+`-separated list of method ids, or a resolve_methods()
# keyword (`headline`, `reference`). A comma list is converted to `+`
# for the `--export` reason given at `comma` above.
METHODS        ?= headline
METHODS_EXPORT  = $(subst $(comma),+,$(METHODS))

# Deployable tree: no results, fixtures, git, logs, compiled Stan binaries.
DEPLOY_EXCLUDES := --exclude .git --exclude $(REFS_ROOT) --exclude tests/fixtures \
                   --exclude AGENTS.md --exclude CLAUDE.md \
                   --exclude logs --exclude .isc_models --exclude tests/testthat/_problems \
                   --exclude '*.Rcheck' --exclude '*~' \
                   --exclude '.nfs*'   # NFS silly-rename of a file an open job holds
# Files whose md5 must match after deploy (everything the cluster executes).
# A make file that includes this one may add paths; `deploy` passes the
# full list to its `verify-deploy` sub-make on the command line, because
# a plain `$(MAKE)` re-reads only this file.
VERIFY_PATHS   := R exec inst/stan inst/extdata inst/manifest inst/examples inst/sites DESCRIPTION NAMESPACE

.PHONY: help test document models-matrix audit deploy deploy-deps verify-deploy \
        deploy-tools setup-remote storage-status \
        smoke smoke-status smoke-log smoke-wait fetch-smoke \
        smoke-est smoke-est-wait smoke-est-log \
        sweep sweep-test sweep-test-wait sweep-test-log sweep-kill \
        runs-status runs-status-finished runs-status-all runs-status-tsv

help:
	@grep -hE '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | sed 's/:.*## / — /'

test: ## run the local test suite
	Rscript -e 'devtools::load_all(".", quiet = TRUE); testthat::test_dir("tests/testthat", reporter = "summary")'

document: ## regenerate NAMESPACE and man/
	Rscript -e 'roxygen2::roxygenise()'

models-matrix: ## [AUDIT=<audit_table.rds>]: write MODELS_METHODS_MATRIX.md from the registries
	Rscript exec/render_models_matrix.R $(if $(AUDIT),--audit $(AUDIT))

audit: ## cluster state before any launch (duplicate masters, orphans, quota)
	ssh $(CLUSTER) 'bash -c "~/bin/cluster_audit.sh status"'

# One-time storage setup. The two `ssh` lines below are the whole
# procedure; `make -n setup-remote` prints them without running them.
#
# The target does not move real results. It moves only smoke and test
# output: `_smoke`, `_compare`, `_queue`, and a `sleep/` that holds
# only `S400` and `S400_<tag>`. Any other entry stops the target,
# including `sleep/S4000` (a prefix match would accept it) and any
# other cell directory. The target then prints the rsync, verify and
# delete commands for the user to run and check by hand. It never
# does a non-atomic cross-filesystem move of a tree that a process
# may be reading, and it never deletes before the verify.
setup-remote: ## create $(SCRATCH_REFS) on Cluster and point $(REFS_ROOT) at it
	ssh $(CLUSTER) 'mkdir -p $(SCRATCH_REFS) && ls -ld $(SCRATCH_REFS)'
	ssh $(CLUSTER) 'set -e; \
	  SRC=$(REMOTE_REFS); DST=$(SCRATCH_REFS); \
	  if [ -L "$$SRC" ]; then \
	    echo "setup-remote: already a symlink: $$SRC -> $$(readlink "$$SRC")"; exit 0; fi; \
	  if [ ! -e "$$SRC" ]; then \
	    ln -s "$$DST" "$$SRC"; echo "setup-remote: created $$SRC -> $$DST"; exit 0; fi; \
	  if [ ! -d "$$SRC" ]; then \
	    echo "REFUSED: $$SRC exists and is neither a directory nor a symlink"; exit 1; fi; \
	  EXTRA=$$(ls -A "$$SRC" | grep -v -x -e _smoke -e _compare -e _queue -e sleep || true); \
	  if [ -n "$$EXTRA" ]; then \
	    echo "REFUSED: $$SRC holds output that is not smoke/test scaffolding:"; \
	    echo "$$EXTRA"; \
	    echo "Nothing was moved. Inspect it, then relocate it yourself:"; \
	    echo "  rsync -a $$SRC/ $$DST/"; \
	    echo "  rsync -ani $$SRC/ $$DST/ | grep -v \"^\\.d\"   # want 0 lines"; \
	    echo "  rm -rf $$SRC && ln -s $$DST $$SRC"; \
	    exit 1; fi; \
	  if [ -d "$$SRC/sleep" ]; then \
	    SX=$$(ls -A "$$SRC/sleep" | grep -v -e "^S400$$" -e "^S400_" || true); \
	    if [ -n "$$SX" ]; then \
	      echo "REFUSED: $$SRC/sleep holds output other than S400 and S400_<tag>:"; echo "$$SX"; exit 1; fi; fi; \
	  CLASH=$$(ls -A "$$SRC" | while read -r e; do if [ -e "$$DST/$$e" ]; then echo "$$e"; fi; done); \
	  if [ -n "$$CLASH" ]; then \
	    echo "REFUSED: these entries already exist under $$DST:"; echo "$$CLASH"; exit 1; fi; \
	  ls -A "$$SRC" | while read -r e; do mv -- "$$SRC/$$e" "$$DST/" || exit 1; done; \
	  rmdir "$$SRC"; ln -s "$$DST" "$$SRC"; \
	  echo "setup-remote: moved the smoke/test output into $$DST and created $$SRC -> $$DST"'
	$(MAKE) storage-status

storage-status: ## where $(REFS_ROOT) points on Cluster, plus both quota dimensions
	ssh $(CLUSTER) 'ls -ld $(REMOTE_REFS); df -h $(SCRATCH_BASE) 2>/dev/null | tail -n 1; quota -s 2>/dev/null | tail -n 4 || true'

deploy: ## rsync the package tree to $(CLUSTER):~/$(CLUSTER_DIR), then verify
	rsync -az --delete --copy-unsafe-links $(DEPLOY_EXCLUDES) ./ $(CLUSTER):~/$(CLUSTER_DIR)/
	ssh $(CLUSTER) 'mkdir -p ~/$(CLUSTER_DIR)/logs'
	ssh $(CLUSTER) 'if [ -L $(REMOTE_REFS) ]; then mkdir -p "$$(readlink $(REMOTE_REFS))"; else mkdir -p $(REMOTE_REFS); fi'
	$(MAKE) verify-deploy VERIFY_PATHS='$(VERIFY_PATHS)'

# Development dependencies, loaded from source on both machines
# (lb_load_dev_deps()). Cluster must have the same checkout. Otherwise the
# cluster runs another version without a warning (for example a posterior
# 1.6.1 checkout without gpdfit on Cluster and 1.7.1 on the local machine).
POSTERIOR_DIR      ?= $(HOME)/src/posterior
## `iwmm` (topipa/iwmm), the moment matching of `brute_mmraw`. Not on
## CRAN and not installed on Cluster: the daemons load this checkout.
## The sweeps use iwmm commit `e53ea0f`: topipa/iwmm main plus the
## split-step fixes of topipa/iwmm#20 and #21.
IWMM_DIR           ?= $(HOME)/src/iwmm
## After a verified rsync, deploy-deps writes `.lb_source_sha` (the local
## git SHA, "-dirty" for uncommitted tracked changes) into each remote
## checkout; the sweep manifest records it (`.lb_dev_dep_sources()`).
## `rsync --delete` removes the old stamp first, so a failed stamp write
## leaves no stale value. Only the files that git tracks are sent: the
## untracked files of a checkout (work in progress) are excluded, and
## `--delete-excluded` removes copies of them on the cluster. The md5
## check compares the tracked R/, DESCRIPTION and NAMESPACE files.
deploy-deps: ## rsync posterior + iwmm source checkouts to Cluster (~/src/…) and verify
	@for d in posterior iwmm; do \
	  case $$d in posterior) src=$(POSTERIOR_DIR) ;; iwmm) src=$(IWMM_DIR) ;; esac; \
	  git -C $$src ls-files --others | sed 's|^|/|' > /tmp/lb_dep_untracked_$$d.txt || exit 1; \
	  echo "deploy-deps: $$d: $$(wc -l < /tmp/lb_dep_untracked_$$d.txt) untracked file(s) not sent"; \
	  rsync -az --delete --delete-excluded --exclude .git --exclude '*.o' --exclude '*.so' \
	    --exclude-from=/tmp/lb_dep_untracked_$$d.txt $$src/ $(CLUSTER):~/src/$$d/ || exit 1; \
	done
	@for d in posterior iwmm; do \
	  case $$d in posterior) src=$(POSTERIOR_DIR) ;; iwmm) src=$(IWMM_DIR) ;; esac; \
	  (cd $$src && git ls-files R DESCRIPTION NAMESPACE | LC_ALL=C sort | xargs md5sum) > /tmp/lb_dep_local.md5; \
	  ssh $(CLUSTER) "cd ~/src/$$d && find R DESCRIPTION NAMESPACE -type f | LC_ALL=C sort | xargs md5sum" > /tmp/lb_dep_remote.md5; \
	  if diff -q /tmp/lb_dep_local.md5 /tmp/lb_dep_remote.md5 >/dev/null; then \
	    echo "deploy-deps verified: $$d ($$(wc -l < /tmp/lb_dep_local.md5) files)"; \
	  else echo "DEPLOY-DEPS MISMATCH in $$d"; diff /tmp/lb_dep_local.md5 /tmp/lb_dep_remote.md5 | head; exit 1; fi; \
	  sha=$$(git -C $$src rev-parse --short=12 HEAD 2>/dev/null || echo unknown); \
	  if [ -n "$$(git -C $$src status --porcelain --untracked-files=no 2>/dev/null)" ]; then sha=$$sha-dirty; fi; \
	  ssh $(CLUSTER) "printf '%s\n' $$sha > ~/src/$$d/.lb_source_sha" && \
	    echo "deploy-deps stamp: $$d .lb_source_sha = $$sha"; \
	done

verify-deploy: ## compare md5 of every file under $(VERIFY_PATHS) local vs remote
	@find -L $(VERIFY_PATHS) -type f ! -name '.nfs*' | LC_ALL=C sort | xargs md5sum > /tmp/loobench_local.md5
	@ssh $(CLUSTER) "cd ~/$(CLUSTER_DIR) && find $(VERIFY_PATHS) -type f ! -name '.nfs*' | LC_ALL=C sort | xargs md5sum" \
	  > /tmp/loobench_remote.md5
	@if diff -q /tmp/loobench_local.md5 /tmp/loobench_remote.md5 >/dev/null; then \
	  echo "deploy verified: $$(wc -l < /tmp/loobench_local.md5) files identical"; \
	else echo "DEPLOY MISMATCH:"; diff /tmp/loobench_local.md5 /tmp/loobench_remote.md5; exit 1; fi

smoke: deploy ## submit exec/smoke_fit.sbatch for CELL=<id> at S=$(S) (after a verified deploy)
	$(DEPLOY_SUBMIT) submit --dir $(CLUSTER_DIR) --job exec/smoke_fit.sbatch \
	  --tag smoke_$(CELL) --export CELL=$(CELL) --export S=$(S)

smoke-status: ## sacct/squeue line for the last smoke test of CELL
	$(DEPLOY_SUBMIT) status smoke_$(CELL)

smoke-log: ## print the log of the last smoke test of CELL
	$(DEPLOY_SUBMIT) log smoke_$(CELL)

smoke-wait: ## block until the smoke test of CELL finishes, then print its log
	$(DEPLOY_SUBMIT) wait smoke_$(CELL) --timeout 3600

smoke-est: deploy ## submit exec/smoke_estimators.sbatch for CELL=<id> METHODS=<a+b> at S=$(S)
	$(DEPLOY_SUBMIT) submit --dir $(CLUSTER_DIR) --job exec/smoke_estimators.sbatch \
	  --tag smokeest_$(CELL) \
	  --export CELL=$(CELL) --export METHODS=$(METHODS_EXPORT) --export S=$(S) \
	  --export FOLDS=$(FOLDS) $(if $(CMDSTAN),--export CMDSTAN=$(CMDSTAN))

smoke-est-wait: ## block until the estimator smoke test of CELL finishes, then print its log
	$(DEPLOY_SUBMIT) wait smokeest_$(CELL) --timeout 6000

smoke-est-log: ## print the log of the last estimator smoke test of CELL
	$(DEPLOY_SUBMIT) log smokeest_$(CELL)

fetch-results: ## rsync per-rep files, sidecars, manifests and queue state back (no fold checkpoints)
	mkdir -p $(REFS_ROOT)
	rsync -az --include '*/' --include '*_rep[0-9][0-9][0-9].rds' --include '*_ij.rds' \
	  --include '*_fitdiag.rds' \
	  --include '_sweep_manifest.json' --include '_queue/*' --include 'master_controls_*.R' \
	  --exclude '*' $(CLUSTER):~/$(CLUSTER_DIR)/$(REFS_ROOT)/ $(REFS_ROOT)/
	@find $(REFS_ROOT) -name '*_rep[0-9][0-9][0-9].rds' | wc -l | xargs echo "per-rep files fetched:"

fetch-smoke: ## copy $(REFS_ROOT)/_smoke results back
	mkdir -p $(REFS_ROOT)/_smoke
	rsync -az $(CLUSTER):~/$(CLUSTER_DIR)/$(REFS_ROOT)/_smoke/ $(REFS_ROOT)/_smoke/

# ── Sweeps: exec/run_sweep.R on Cluster ───────────────────────────────
#
# `sweep` is the only launch path: a verified deploy, then a tmux-detached
# master through exec/run_sweep_launch.sh. Never use a bare `&`: the
# master then stops with the ssh connection and leaves orphaned SLURM
# daemons and half-written per-rep files.
#
# Order of work before a full sweep:
#   make audit                     # duplicate masters, orphans, quota
#   make sweep-test ARGS="..."     # mandatory smoke test when the code changed
#   make runs-status               # is this (cell, S) already running?
#   make sweep ARGS="..."          # launch
#
# SESSION is the tmux session name. `sweep` passes it to run_sweep.R
# as --job-name, so the SLURM job name equals the session name. The
# JOBNAME default below is then correct for `sweep-kill`.
# When ARGS carries its own --job-name, `sweep` adds none, and the SLURM
# job takes that name; pass JOBNAME=<that name> to `sweep-kill` then.
# run_sweep.R's own default (lb_<cell>, from the cells) applies only to
# a direct run without --job-name. `make runs-status` prints both columns.
SESSION   ?= lb_$(shell date +%m%d%H%M)
ARGS      ?=
JOBNAME   ?= $(SESSION)
CONFIRM   ?= 0
DAYS      ?= 7
RUNS_ARGS ?=
space     := $(subst ,, )
# `sbatch --export` splits its value on commas and cannot carry a space.
# ARGS is therefore sent with `+` for a space and `@` for a comma, and
# exec/sweep_test.sbatch turns them back. The two must differ: if both
# became `+`, the job would turn `+` into a space, and `--methods a,b`
# would arrive as `--methods a b`.
ARGS_EXPORT = $(subst $(space),+,$(subst $(comma),@,$(strip $(ARGS))))
# `sweep` always names the SLURM job after the tmux SESSION, unless ARGS
# already carries a --job-name. Three names must be equal; otherwise
# the sweep counts or cancels the wrong daemons:
#   * run_sweep.R's runtime$job_name (what count_slurm_jobs() counts),
#   * cluster_config_for()'s --job-name in the sbatch preamble,
#   * JOBNAME below, which is what `sweep-kill` cancels.
# run_sweep.R always keeps the first two equal. The session name passed
# here makes the third equal to them, so the JOBNAME default (= SESSION)
# is correct and the user does not repeat it. The name is also unique
# per launch, so two concurrent sweeps do not count each other's
# daemons.
SWEEP_JOBNAME = $(if $(findstring --job-name,$(ARGS)),, --job-name $(SESSION))
SWEEP_ARGS  = $(strip $(ARGS)$(if $(CMDSTAN), --cmdstan $(CMDSTAN))$(SWEEP_JOBNAME))

deploy-tools: ## copy tools/cluster_runs_summary.sh to $(CLUSTER):~/bin, then verify by md5
	ssh $(CLUSTER) 'mkdir -p ~/bin'
	rsync -az tools/cluster_runs_summary.sh $(CLUSTER):~/bin/cluster_runs_summary.sh
	@ssh $(CLUSTER) 'chmod +x ~/bin/cluster_runs_summary.sh; md5sum ~/bin/cluster_runs_summary.sh' \
	  | cut -d' ' -f1 > /tmp/loobench_tools_remote.md5
	@md5sum tools/cluster_runs_summary.sh | cut -d' ' -f1 > /tmp/loobench_tools_local.md5
	@if diff -q /tmp/loobench_tools_local.md5 /tmp/loobench_tools_remote.md5 >/dev/null; then \
	  echo "deploy-tools verified: cluster_runs_summary.sh"; \
	else echo "DEPLOY-TOOLS MISMATCH: cluster_runs_summary.sh"; exit 1; fi

sweep: ## ARGS="--models … --methods … --S … --reps …" [SESSION=…]: deploy, then tmux-launch the master
	@test -n "$(strip $(ARGS))" || { \
	  echo 'usage: make sweep ARGS="--models sleep --methods headline --S 4000 --reps 100" [SESSION=name]'; \
	  exit 2; }
	$(MAKE) deploy && $(MAKE) deploy-deps && $(MAKE) deploy-tools
	ssh $(CLUSTER) 'bash -lc "cd ~/$(CLUSTER_DIR) && exec/run_sweep_launch.sh $(SESSION) -- $(SWEEP_ARGS)"'
	@echo "session $(SESSION); jobname $(JOBNAME); watch it with: make runs-status"
	@echo "stop it with: make sweep-kill SESSION=$(SESSION) JOBNAME=$(JOBNAME) CONFIRM=1"

sweep-test: deploy ## ARGS="…": `run_sweep.R $(ARGS) --test --site local` as ONE sbatch job
	@test -n "$(strip $(ARGS))" || { \
	  echo 'usage: make sweep-test ARGS="--models sleep --methods headline"'; exit 2; }
	$(DEPLOY_SUBMIT) submit --dir $(CLUSTER_DIR) --job exec/sweep_test.sbatch \
	  --tag sweeptest --export ARGS=$(ARGS_EXPORT) \
	  $(if $(CMDSTAN),--export CMDSTAN=$(CMDSTAN))

sweep-test-wait: ## block until the last sweep-test finishes, then print its log
	$(DEPLOY_SUBMIT) wait sweeptest --timeout 7200

sweep-test-log: ## print the log of the last sweep-test
	$(DEPLOY_SUBMIT) log sweeptest

sweep-kill: ## SESSION=<name> [JOBNAME=<slurm name>] [CONFIRM=1]: stop a master and its daemons
	@test -n "$(strip $(SESSION))" || { \
	  echo 'usage: make sweep-kill SESSION=lb_09241200 JOBNAME=lb_sleep CONFIRM=1'; exit 2; }
	@echo "target session=$(SESSION) jobname=$(JOBNAME) confirm=$(CONFIRM)"
	ssh $(CLUSTER) 'bash -lc "cd ~/$(CLUSTER_DIR) && exec/run_sweep_launch.sh kill $(SESSION) $(JOBNAME) $(if $(filter 1,$(CONFIRM)),--confirm)"'

runs-status: ## structured table of running loobench sweeps (tools/cluster_runs_summary.sh)
	ssh $(CLUSTER) 'bash -lc "~/bin/cluster_runs_summary.sh $(RUNS_ARGS)"'

runs-status-finished: RUNS_ARGS = --finished --days $(DAYS)
runs-status-finished: runs-status ## recently finished sweeps (DAYS=7 by default)

runs-status-all: RUNS_ARGS = --all --days $(DAYS)
runs-status-all: runs-status ## running plus recently finished, in two sections

runs-status-tsv: RUNS_ARGS = --tsv
runs-status-tsv: runs-status ## the running section as TSV, for parsing

# Daemon logs: one job-name directory per sweep under
# $LOOBENCH_DAEMON_LOG_DIR (Cluster environment); if it is unset or empty,
# logs/daemons/. The target refuses a directory whose name is not
# `daemons`, because it deletes every old subdirectory there. A
# directory's mtime changes when a daemon adds its file, so a running
# sweep's directory is never older than its newest daemon. Without
# CONFIRM=1 the target only lists what it would delete.
DAYS_LOGS ?= 30
prune-daemon-logs: ## [DAYS_LOGS=30] [CONFIRM=1]: list (delete) Cluster daemon-log dirs unchanged for DAYS_LOGS days
	ssh $(CLUSTER) 'cd ~/$(CLUSTER_DIR) 2>/dev/null && cd "$${LOOBENCH_DAEMON_LOG_DIR:-logs/daemons}" 2>/dev/null || exit 0; echo "daemon log dir: $$PWD"; case $$PWD in */daemons) ;; *) echo "refuse: the directory name is not daemons" >&2; exit 1;; esac; find . -mindepth 1 -maxdepth 1 -type d -mtime +$(DAYS_LOGS) -printf "%TY-%Tm-%Td  %p\n" | sort; $(if $(filter 1,$(CONFIRM)),find . -mindepth 1 -maxdepth 1 -type d -mtime +$(DAYS_LOGS) -exec rm -rf {} + && echo deleted,echo "(list only; CONFIRM=1 deletes)")'

# Requested vs measured memory per job name (tools/cluster_mem_audit.sh),
# the number that sizes `resources$mem` in R/registry_models.R. SINCE is a
# sacct -S value; PATTERN a grep -E on the job name.
SINCE   ?= $(shell date -d '2 days ago' +%Y-%m-%dT%H:%M)
PATTERN ?= ^(q[0-9]{3}_|lb|sf)
mem-audit: ## requested vs measured MaxRSS per job name since SINCE (default 2 days)
	rsync -az tools/cluster_mem_audit.sh $(CLUSTER):~/bin/cluster_mem_audit.sh
	ssh $(CLUSTER) 'bash -lc "~/bin/cluster_mem_audit.sh $(SINCE) \"$(PATTERN)\""'

# ── Included fragments ────────────────────────────────────────────────
#
# `mk/*.mk` holds the targets of the queue runner, the equivalence
# report and anything else that has its own file. `-include` (with the
# leading dash) does not fail when the directory is empty or absent, so
# a checkout without `mk/` still builds. It is last on purpose: the
# first target of a makefile is its default goal, and `help` must stay
# that target.
-include mk/*.mk
