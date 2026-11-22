#!/usr/bin/env bash
# run_sweep_launch.sh --- detached tmux launcher for exec/run_sweep.R on
# the login node of a SLURM cluster, and the matching safe kill.
#
# usage:
#   run_sweep_launch.sh <session-name> -- <run_sweep.R args...>
#   run_sweep_launch.sh kill <session-name> [<job-name>] [--confirm]
#
# run_sweep.R receives the arguments after `--` as they are given. The
# tmux session runs in LOOBENCH_DIR, so run_sweep.R resolves the value
# of a file flag (`--cells-file`, `--methods-file`, `--site-file`)
# there. Give an absolute path for a file outside that directory. Only
# the master reads a methods file: the method entries go to the SLURM
# daemons in the task runtime.
#
# Why tmux and never a bare `&`: the mirai master must continue after
# the ssh connection closes. A master started with `&` stops when the
# connection closes; its SLURM daemons become orphans and the per-rep
# files are left half-written.
#
# Before it starts anything the launcher refuses when
#   * a tmux session of the same name exists, or
#   * a run_sweep.R master is already running on a cell that overlaps
#     the requested `--models` with the same `--S` and `--tag`
#     (`LOOBENCH_PRECHECK`, when set, plus a per-cell comparison).
#     Another S or tag is another sweep directory.
# The second test stops a duplicate launch: two masters on one (cell, S)
# cell double-submit daemons and race on the same checkpoint directory.
#
# The shell setup must load the same R as the `shell_setup` lines of the
# site. Without a shell setup, `tmux new-session -d` in a single
# `ssh '...'` can fail with `command not found: Rscript`.
#
# Settings of the cluster, read from the environment:
#   LOOBENCH_SHELL_SETUP  shell code that makes `Rscript` available, for
#                         example `source /etc/profile; module load r`.
#                         The launcher runs it before tmux and again
#                         inside the session. Empty: `Rscript` must be on
#                         the PATH already.
#   LOOBENCH_PRECHECK     optional command that checks the cluster state
#                         before a launch. The launcher calls it as
#                         `$LOOBENCH_PRECHECK check run_sweep`; a non-zero
#                         exit means that a master is already running.
#   LOOBENCH_SITE, LOOBENCH_SITE_FILE, LOOBENCH_SITE_DIR
#                         the site of the masters (see run_sweep.R).
# The launcher first sources the file `exec/launch_env.sh` of the
# package tree (or the file in LOOBENCH_LAUNCH_ENV), so that the file can
# set these values for one cluster. `inst/examples/launch_env.sh` is an
# example.

set -u -o pipefail

# The package tree: LOOBENCH_DIR, else the tree that holds this script,
# so that a launch from a test tree runs in that tree.
LOOBENCH_DIR="${LOOBENCH_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

# Local settings of this cluster (see the header).
LAUNCH_ENV="${LOOBENCH_LAUNCH_ENV:-$LOOBENCH_DIR/exec/launch_env.sh}"
if [ -f "$LAUNCH_ENV" ]; then
  # shellcheck disable=SC1090
  . "$LAUNCH_ENV"
fi
SHELL_SETUP="${LOOBENCH_SHELL_SETUP:-}"
PRECHECK="${LOOBENCH_PRECHECK:-}"

# The master is the R process that runs the file. A shell whose command
# line contains "run_sweep.R" is not the master (a pattern that matches
# a wrapper kills the wrapper). Only R writes `--file=`, and
# `master_pids` also requires the process to be R.
#
# The leading `[-]` is necessary. getopt reads a `pgrep -f` pattern that
# starts with `--` as an option, and pgrep stops with an error. With
# stderr redirected, the guard then finds no master and reports
# nothing. A test with a fake master shows this behavior.
MASTER_PATTERN='[-]-file=[^ ]*run_sweep[.]R'

die() { echo "run_sweep_launch.sh: $*" >&2; exit 2; }

usage() { sed -n '3,7p' "$0"; exit 2; }

# PIDs of real run_sweep.R masters (R processes only, never this script).
master_pids() {
  local pid comm
  for pid in $(pgrep -u "$USER" -f "$MASTER_PATTERN" 2>/dev/null); do
    [ "$pid" = "$$" ] && continue
    comm=$(ps -o comm= -p "$pid" 2>/dev/null | tr -d ' ')
    case "$comm" in
      R|Rscript|exec) echo "$pid" ;;
    esac
  done
}

# "<pid> <command line>" for each master.
master_lines() {
  local pid
  for pid in $(master_pids); do
    echo "$pid $(ps -o args= -p "$pid" 2>/dev/null)"
  done
}

# Normalize a cell list: `+` is the sbatch --export separator, `,` the
# shell one; run_sweep.R accepts both.
norm_cells() { echo "${1//+/,}"; }

# Value of `--models` in a command line ("" when absent).
models_of() {
  echo "$1" \
    | grep -oE -- '--models[= ]+[^ ]+' \
    | head -1 \
    | sed -E 's/^--models[= ]+//'
}

# Value of the flag $2 (`--S`, `--tag`) in the command line $1 ("" when
# absent).
opt_of() {
  echo "$1" \
    | grep -oE -- "$2[= ]+[^ ]+" \
    | head -1 \
    | sed -E "s/^$2[= ]+//"
}

# Do the command lines $1 and $2 write different sweep directories for
# the same cell? A sweep directory is `<cell>/S<S>[_<tag>]`, so two
# masters with different `--S` or different `--tag` do not share a
# directory. A line without `--S` (for example a `--manifest-row`
# launch) counts as the same S, so the guard stays on.
other_dirs() {
  local s1 s2
  s1=$(opt_of "$1" --S)
  s2=$(opt_of "$2" --S)
  if [ -n "$s1" ] && [ -n "$s2" ] && [ "$s1" != "$s2" ]; then return 0; fi
  [ -n "$s1" ] && [ -n "$s2" ] && [ "$(opt_of "$1" --tag)" != "$(opt_of "$2" --tag)" ]
}

# Does cell list $1 intersect cell list $2? "all" intersects everything.
cells_overlap() {
  local want=$1 have=$2 x
  { [ -z "$want" ] || [ -z "$have" ]; } && return 1
  { [ "$want" = "all" ] || [ "$have" = "all" ]; } && return 0
  local IFS=','
  for x in $want; do
    case ",$have," in *",$x,"*) return 0 ;; esac
  done
  return 1
}

# ── kill mode ─────────────────────────────────────────────────────────
# Prints what it would kill, and acts only with --confirm. Three steps in
# this order: kill the master,
# verify that it stopped, then cancel its daemons by job name in groups of
# at most 20, with 30 s between groups. A bulk cancel races the 5-30 s
# lag of squeue, and the master then cancels daemons that just started
# work. This mode does not change the sweep directory.

kill_mode() {
  local session=${1:-} jobname=${2:-} confirm=${3:-}
  [ -n "$session" ] || die "kill needs a session name"
  [ -n "$jobname" ] && [ "$jobname" != "--confirm" ] || jobname="$session"
  [ "${2:-}" = "--confirm" ] && confirm="--confirm"

  local n_jobs
  n_jobs=$(squeue -u "$USER" -n "$jobname" --noheader 2>/dev/null | wc -l)

  echo "== would kill =="
  echo "-- tmux session --"
  if tmux has-session -t "=$session" 2>/dev/null; then
    echo "  $session (running)"
  else
    echo "  $session (absent)"
  fi
  # Only the masters of this job name. The command line of each master
  # has `--job-name <jobname>`. A kill of every run_sweep.R master would
  # also stop the other sweeps of the queue.
  local mine
  mine=$(master_lines | grep -E -- "--job-name[= ]+$jobname( |$)" || true)
  echo "-- run_sweep.R masters with --job-name $jobname --"
  [ -n "$mine" ] && echo "$mine" | sed 's/^/  /'
  [ -z "$mine" ] && echo "  (none)"
  local others
  others=$(master_lines | grep -vE -- "--job-name[= ]+$jobname( |$)" || true)
  [ -n "$others" ] && echo "-- other masters (left alone) --" \
    && echo "$others" | sed 's/^/  /'
  echo "-- SLURM jobs named $jobname --"
  echo "  $n_jobs job(s)"

  if [ "$confirm" != "--confirm" ]; then
    echo
    echo "dry run. Re-run with --confirm to kill:"
    echo "  exec/run_sweep_launch.sh kill $session $jobname --confirm"
    return 0
  fi

  echo
  echo "== killing =="
  # `tmux kill-session`, never `pkill -f tmux`. The command line of the
  # tmux server is the command that started it first, so a pattern kill
  # can also kill every other session of this user.
  tmux kill-session -t "=$session" 2>/dev/null && echo "tmux session $session killed"
  local pids
  pids=$(echo "$mine" | awk 'NF { print $1 }' | tr '\n' ' ')
  if [ -n "${pids// /}" ]; then
    # shellcheck disable=SC2086
    kill -TERM $pids 2>/dev/null && echo "sent TERM to $pids"
    sleep 5
  fi
  echo "masters of $jobname left: $(master_lines | grep -cE -- "--job-name[= ]+$jobname( |$)" || true)"
  echo "masters in total       : $(master_pids | wc -l)"

  local ids batch i
  ids=$(squeue -u "$USER" -n "$jobname" --noheader -o '%i' 2>/dev/null | tr '\n' ' ')
  if [ -z "${ids// /}" ]; then
    echo "no SLURM jobs named $jobname"
    return 0
  fi
  # shellcheck disable=SC2086
  set -- $ids
  while [ $# -gt 0 ]; do
    batch=""; i=0
    while [ $# -gt 0 ] && [ $i -lt 20 ]; do
      batch="$batch $1"; shift; i=$((i + 1))
    done
    echo "scancel$batch"
    # shellcheck disable=SC2086
    scancel $batch || true
    if [ $# -gt 0 ]; then echo "sleeping 30 s before the next batch"; sleep 30; fi
  done
  echo "remaining: $(squeue -u "$USER" -n "$jobname" --noheader 2>/dev/null | wc -l)"
}

# ── argument handling ─────────────────────────────────────────────────

[ $# -ge 1 ] || usage
if [ "$1" = "kill" ]; then
  shift
  kill_mode "${1:-}" "${2:-}" "${3:-}"
  exit $?
fi
if [ "$1" = "-h" ] || [ "$1" = "--help" ]; then usage; fi

SESSION=$1; shift
case "$SESSION" in
  *[!A-Za-z0-9_.-]*) die "session name '$SESSION' has a character outside [A-Za-z0-9_.-]" ;;
esac
[ "${1:-}" = "--" ] || die "the session name must be followed by '--' and the run_sweep.R arguments"
shift
[ $# -ge 1 ] || die "no run_sweep.R arguments after '--'"
SWEEP_ARGS=("$@")

# ── site: always explicit ─────────────────────────────────────────────
# run_sweep.R takes `LOOBENCH_SITE`, else `local`, when no --site is
# given. A master in tmux on a login node with local daemons would run
# the whole sweep on the login node. So the launcher passes a site. It
# takes the first of: the `--site` or `--site-file` in the arguments,
# `LOOBENCH_SITE_FILE` as `--site-file`, or `LOOBENCH_SITE`. If none is
# set, the launcher stops. Both variables set is an error. The site file goes on the
# command line, because a tmux session can start with the environment
# of the tmux server instead of this shell. A `--test` run gets no
# site; on a login node run_sweep.R then stops (login-node guard,
# R/sweep_cli.R). Run smoke tests as a SLURM job.
HAS_SITE=0
for a in "${SWEEP_ARGS[@]}"; do
  case "$a" in --site|--site=*|--site-file|--site-file=*|--test) HAS_SITE=1 ;; esac
done
if [ "$HAS_SITE" = "0" ]; then
  if [ -n "${LOOBENCH_SITE_FILE:-}" ]; then
    [ -z "${LOOBENCH_SITE:-}" ] \
      || die "LOOBENCH_SITE and LOOBENCH_SITE_FILE are both set; unset one, or give --site or --site-file"
    [ -f "$LOOBENCH_SITE_FILE" ] || die "LOOBENCH_SITE_FILE not found: $LOOBENCH_SITE_FILE"
    # Absolute: the tmux session runs in LOOBENCH_DIR.
    SITE_FILE_ABS="$(cd "$(dirname "$LOOBENCH_SITE_FILE")" && pwd)/$(basename "$LOOBENCH_SITE_FILE")"
    SWEEP_ARGS+=(--site-file "$SITE_FILE_ABS")
    echo "site: no --site in the arguments; added --site-file $SITE_FILE_ABS"
  elif [ -n "${LOOBENCH_SITE:-}" ]; then
    SWEEP_ARGS+=(--site "$LOOBENCH_SITE")
    echo "site: no --site in the arguments; added --site $LOOBENCH_SITE"
  else
    die "no site: give --site or --site-file after '--', or set LOOBENCH_SITE or LOOBENCH_SITE_FILE"
  fi
fi

command -v tmux >/dev/null 2>&1 || die "tmux is not on the PATH"
[ -d "$LOOBENCH_DIR" ] || die "LOOBENCH_DIR does not exist: $LOOBENCH_DIR"
[ -f "$LOOBENCH_DIR/exec/run_sweep.R" ] \
  || die "$LOOBENCH_DIR/exec/run_sweep.R not found (copy the package tree first)"

# ── guard 1: a session of this name ────────────────────────────────────
if tmux has-session -t "=$SESSION" 2>/dev/null; then
  echo "run_sweep_launch.sh: tmux session '$SESSION' already exists." >&2
  echo "  attach : tmux attach -t $SESSION" >&2
  echo "  kill   : exec/run_sweep_launch.sh kill $SESSION <job-name> --confirm" >&2
  exit 3
fi

# ── guard 2: another master on the same cells ─────────────────────────
WANT_CELLS=$(norm_cells "$(models_of "${SWEEP_ARGS[*]}")")
# The queue launches rows by --manifest-row K, not by --models. Read the
# cell from the deployed manifest, so that the duplicate-master guard has
# a cell to compare. Without it, the guard refuses every queue launch.
if [ -z "$WANT_CELLS" ]; then
  MROW=""
  set -- ${SWEEP_ARGS[*]}
  while [ $# -gt 0 ]; do
    case "$1" in --manifest-row) MROW="$2"; shift 2 ;; *) shift ;; esac
  done
  if [ -n "$MROW" ] && [ -f "$LOOBENCH_DIR/inst/manifest/sweeps.csv" ]; then
    WANT_CELLS=$(awk -F',' -v k="$MROW" 'NR==k+1 {gsub(/"/,"",$1); print $1}' \
                   "$LOOBENCH_DIR/inst/manifest/sweeps.csv")
    WANT_CELLS=$(norm_cells "$WANT_CELLS")
    [ -n "$WANT_CELLS" ] && echo "cells from manifest row $MROW: $WANT_CELLS"
  fi
fi
[ -n "$WANT_CELLS" ] || die "the arguments carry neither --models nor --manifest-row"

AUDIT_SAYS_BUSY=0
if [ -n "$PRECHECK" ]; then
  if [ -x "$PRECHECK" ]; then
    if "$PRECHECK" check run_sweep >/dev/null 2>&1; then
      echo "precheck: no run_sweep master running"
    else
      AUDIT_SAYS_BUSY=1
      echo "precheck: a run_sweep master is already running; comparing its cells"
    fi
  else
    echo "WARNING: LOOBENCH_PRECHECK is not an executable file: $PRECHECK" >&2
  fi
fi

RUNNING=$(master_lines)
if [ -n "$RUNNING" ]; then
  while IFS= read -r line; do
    [ -z "$line" ] && continue
    have=$(norm_cells "$(models_of "$line")")
    if other_dirs "${SWEEP_ARGS[*]}" "$line"; then
      echo "note: a master runs cell(s) of '$WANT_CELLS' with another --S or --tag (other directories)"
      continue
    fi
    if cells_overlap "$WANT_CELLS" "$have"; then
      echo "run_sweep_launch.sh: a master already runs cell(s) that overlap '$WANT_CELLS':" >&2
      echo "  $line" >&2
      echo "  pgrep -af run_sweep.R   # the masters on this login node" >&2
      exit 4
    fi
  done <<< "$RUNNING"
  echo "note: other run_sweep masters are running, none on '$WANT_CELLS'"
elif [ "$AUDIT_SAYS_BUSY" = "1" ]; then
  echo "note: the precheck flagged a master that this login node cannot see" >&2
fi

# ── launch ────────────────────────────────────────────────────────────
mkdir -p "$LOOBENCH_DIR/logs"
LOG="logs/sweep_${SESSION}.log"

# Run the shell setup before tmux, so a new tmux server inherits the
# environment. The same setup runs inside the session, so an existing
# server with another environment cannot break the master. The script
# relaxes `set -u` for the setup, because profile scripts and module
# functions read variables that they do not always define.
if [ -n "$SHELL_SETUP" ]; then
  set +u
  eval "$SHELL_SETUP" || { set -u; die "LOOBENCH_SHELL_SETUP failed: $SHELL_SETUP"; }
  set -u
fi
command -v Rscript >/dev/null 2>&1 \
  || die "Rscript is not on the PATH. Set LOOBENCH_SHELL_SETUP to the shell code that makes it available."
# Without `sbatch` this is not the login node of a SLURM cluster, and the
# tmux session would run the whole sweep on this machine.
if ! command -v sbatch >/dev/null 2>&1 && [ "${LOOBENCH_SKIP_SLURM_CHECK:-0}" != "1" ]; then
  die "no 'sbatch' on the PATH: this launcher runs on the login node of a SLURM cluster.
  To run here on purpose: LOOBENCH_SKIP_SLURM_CHECK=1"
fi

ARGS_Q=$(printf ' %q' "${SWEEP_ARGS[@]}")
LOG_Q=$(printf %q "$LOG")
# A session of a running tmux server gets the environment of the server,
# not of this shell. The launcher therefore passes the write guard
# (lb_config(): directories that loobench must not write into) and the
# daemon log directory explicitly.
ENV_EXPORT=""
if [ -n "${LOOBENCH_PROTECTED_ROOTS:-}" ]; then
  ENV_EXPORT="export LOOBENCH_PROTECTED_ROOTS=$(printf %q "$LOOBENCH_PROTECTED_ROOTS"); "
fi
if [ -n "${LOOBENCH_DAEMON_LOG_DIR+set}" ]; then
  ENV_EXPORT="${ENV_EXPORT}export LOOBENCH_DAEMON_LOG_DIR=$(printf %q "$LOOBENCH_DAEMON_LOG_DIR"); "
else
  ENV_EXPORT="${ENV_EXPORT}unset LOOBENCH_DAEMON_LOG_DIR; "
fi
# Export each setting that a child launcher (the queue starts
# run_sweep_launch.sh) and the R process read. Export a variable only
# when it is set, and unset it otherwise, so that the environment of a
# running tmux server does not change the session. A relative path
# becomes absolute, because the session runs in LOOBENCH_DIR.
for v in LOOBENCH_SITE_FILE LOOBENCH_SITE_DIR LOOBENCH_LAUNCH_ENV; do
  if [ -n "${!v:-}" ]; then
    case "${!v}" in
      /*) ;;
      "~") printf -v "$v" '%s' "$HOME" ;;
      "~/"*) printf -v "$v" '%s/%s' "$HOME" "${!v#\~/}" ;;
      *) printf -v "$v" '%s/%s' "$PWD" "${!v}" ;;
    esac
  fi
done
for v in LOOBENCH_SHELL_SETUP LOOBENCH_PRECHECK LOOBENCH_LAUNCH_ENV \
         LOOBENCH_SITE LOOBENCH_SITE_FILE LOOBENCH_SITE_DIR \
         POSTERIOR_DIR IWMM_DIR; do
  if [ -n "${!v+set}" ]; then
    ENV_EXPORT="${ENV_EXPORT}export $v=$(printf %q "${!v}"); "
  else
    ENV_EXPORT="${ENV_EXPORT}unset $v; "
  fi
done
# The setup ends with a line break, so a comment or a final `;` or `&`
# in it cannot change the commands after it.
SETUP_INNER=""
[ -n "$SHELL_SETUP" ] && SETUP_INNER="$SHELL_SETUP"$'\n'
INNER="set -o pipefail; ${SETUP_INNER}\
cd $(printf %q "$LOOBENCH_DIR") || exit 1; \
${ENV_EXPORT}export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; \
echo \"== run_sweep $SESSION on \$(hostname) \$(date)\" | tee -a $LOG_Q; \
Rscript exec/run_sweep.R$ARGS_Q 2>&1 | tee -a $LOG_Q; rc=\$?; \
echo \"EXIT=\$rc\" | tee -a $LOG_Q"

tmux new-session -d -s "$SESSION" bash -c "$INNER" || die "tmux new-session failed"
sleep 1
tmux has-session -t "=$SESSION" 2>/dev/null \
  || die "the tmux session stopped at once; read $LOOBENCH_DIR/$LOG"

echo "launched run_sweep.R in tmux session '$SESSION'"
echo "  args    : ${SWEEP_ARGS[*]}"
echo "  attach  : ssh $(hostname) -t 'tmux attach -t $SESSION'"
echo "  log     : $LOOBENCH_DIR/$LOG"
echo "  tail    : ssh $(hostname) \"tail -5 $LOOBENCH_DIR/$LOG\" | tr '\\r' '\\n' | tail -5"
echo "  kill    : exec/run_sweep_launch.sh kill $SESSION <job-name> --confirm"
