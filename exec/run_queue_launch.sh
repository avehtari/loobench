#!/usr/bin/env bash
# run_queue_launch.sh --- detached tmux launcher for exec/run_queue.R on
# the login node of a SLURM cluster, plus its status and stop modes.
#
# usage:
#   run_queue_launch.sh [-- <run_queue.R args...>]
#   run_queue_launch.sh status
#   run_queue_launch.sh stop [--confirm]
#
# The queue is one R process that runs for a long time. It launches
# run_sweep.R masters, waits for them and writes state.csv. It must
# continue after the ssh connection closes, so it runs inside tmux and
# never behind a bare `&` (a process behind a bare `&` stops when the
# connection closes). If a closing connection kills the queue, its
# masters become orphans and its state file is stale. The next start
# then launches again rows that are already
# running.
#
# One queue at a time: the session name is fixed (`lbqueue`) and the
# launcher refuses when it exists. Two queues would read one state file
# and double-submit every row. The launcher therefore always gives
# run_queue.R the state path as `--state <path>`: the process guard and
# `stop` find a running queue by those two words in its argument list.
#
# `stop` kills the queue only. It does not stop the running masters and
# their SLURM daemons, for two reasons:
#   * cancelling many daemons at once causes task failures through
#     the squeue-lag race;
#   * a master that keeps running keeps writing fold checkpoints, and a
#     restarted queue adopts it (`tmux has-session` + the EXIT= line).
# To stop one master use `exec/run_sweep_launch.sh kill <q...> --confirm`.
#
# The queue launcher uses the cluster settings of run_sweep_launch.sh
# (LOOBENCH_SHELL_SETUP, LOOBENCH_PRECHECK, LOOBENCH_SITE and
# `exec/launch_env.sh`); see its header. The queue session exports them
# to the masters that it starts.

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
SESSION="${LOOBENCH_QUEUE_SESSION:-lbqueue}"
STATE_DIR="${LOOBENCH_QUEUE_DIR:-refs_loobench/_queue}"
SUMMARY="$LOOBENCH_DIR/$STATE_DIR/summary.md"
STATE="$LOOBENCH_DIR/$STATE_DIR/state.csv"

# The queue is the R process that runs the file. A shell whose command
# line names the file is not the queue (a pattern that matches a wrapper
# shell kills the wrapper). Only R writes `--file=`. The leading `[-]`
# stops the getopt of pgrep from reading the pattern as an option (the
# same reason as in run_sweep_launch.sh).
QUEUE_PATTERN='[-]-file=[^ ]*run_queue[.]R'

die() { echo "run_queue_launch.sh: $*" >&2; exit 2; }

usage() { sed -n '3,9p' "$0"; exit 2; }

queue_pids() {
  local pid comm
  for pid in $(pgrep -u "$USER" -f "$QUEUE_PATTERN" 2>/dev/null); do
    [ "$pid" = "$$" ] && continue
    comm=$(ps -o comm= -p "$pid" 2>/dev/null | tr -d ' ')
    case "$comm" in
      R|Rscript|exec) echo "$pid" ;;
    esac
  done
}

# The state file that run_queue.R writes when its command line has no
# `--state` flag. The default is a constant of that script, relative to
# its working directory; no environment variable changes it.
QUEUE_STATE_DEFAULT='refs_loobench/_queue/state.csv'

# `realpath -m` of GNU coreutils resolves `.`, `..` and symlinks in a
# path whose file does not exist yet. A system without it falls back to
# the text comparison of `queue_pids_mine_text`.
HAVE_REALPATH=0
realpath -m / >/dev/null 2>&1 && HAVE_REALPATH=1

# The working directory of a running process, from the process table.
# A pid that stopped, a system without /proc and a directory that is
# removed give the package tree of this launcher.
proc_cwd() {
  local d=""
  d=$(readlink "/proc/$1/cwd" 2>/dev/null) || d=""
  [ -n "$d" ] && [ -d "$d" ] || d="$LOOBENCH_DIR"
  printf '%s\n' "$d"
}

# One state path, resolved against a working directory.
resolve_state() {
  local path=$1 base=$2
  case "$path" in
    /*) ;;
    *) path="$base/$path" ;;
  esac
  realpath -m "$path" 2>/dev/null || printf '%s\n' "$path"
}

# The `--state` value of an argument list. Both forms of the flag: this
# launcher writes `--state <path>`, and a queue started by hand can
# write `--state=<path>`. A list with no `--state` word, and a `--state`
# with no value, give the default state file of `exec/run_queue.R`.
state_of_args() {
  local args=" $1 " rest state
  args=${args//--state=/--state }
  case "$args" in
    *" --state "*) rest=${args#* --state }
                   state=${rest%% *} ;;
    *) state="" ;;
  esac
  [ -n "$state" ] || state=$QUEUE_STATE_DEFAULT
  printf '%s\n' "$state"
}

# The queue processes that use this state file. Two queues with two
# state files (for example the default queue and a second queue with
# session `lbqueue_ij`, `LOOBENCH_QUEUE_DIR=refs_loobench/_queue_ij`) can
# run at the same time. Only a second queue on the same state file
# double-submits.
#
# The comparison is between absolute paths, so two spellings of one
# file are one file. A relative `--state` value of a process is
# relative to the working directory of that process, and a process
# whose argument list has no `--state` word writes the default state
# file in that directory. A queue in another package tree therefore
# writes another file and does not refuse this launch.
queue_pids_mine() {
  if [ "$HAVE_REALPATH" = 0 ]; then
    queue_pids_mine_text
    return 0
  fi
  local pid args state mine
  mine=$(resolve_state "$STATE" "$PWD")
  for pid in $(queue_pids); do
    args=$(ps -o args= -p "$pid" 2>/dev/null)
    # The exact text of this launcher's state path first: the process
    # table gives one string, so a path with a space cannot be cut out
    # of it as a word.
    case " ${args//--state=/--state } " in
      *" --state $STATE "*) echo "$pid"; continue ;;
    esac
    state=$(state_of_args "$args")
    if [ "$(resolve_state "$state" "$(proc_cwd "$pid")")" = "$mine" ]; then
      echo "$pid"
    fi
  done
  return 0
}

# The comparison for a system without `realpath -m`: the two spellings
# of the state path of this launcher, as text.
queue_pids_mine_text() {
  local pid args
  for pid in $(queue_pids); do
    args=$(ps -o args= -p "$pid" 2>/dev/null)
    args=${args//--state=/--state }
    case " $args " in
      *" --state $STATE_DIR/state.csv "*|*" --state $STATE "*) echo "$pid" ;;
      *" --state "*) ;;
      *) if [ "$STATE_DIR/state.csv" = "$QUEUE_STATE_DEFAULT" ]; then
           echo "$pid"
         fi ;;
    esac
  done
}

latest_log() {
  ls -1t "$LOOBENCH_DIR"/logs/queue_*.log 2>/dev/null | head -1
}

# ── status mode ───────────────────────────────────────────────────────
status_mode() {
  echo "== session =="
  if tmux has-session -t "=$SESSION" 2>/dev/null; then
    echo "  $SESSION (running)"
  else
    echo "  $SESSION (absent)"
  fi
  echo "  queue pid(s): $(queue_pids | tr '\n' ' ')"
  echo
  echo "== $SUMMARY =="
  if [ -f "$SUMMARY" ]; then
    cat "$SUMMARY"
  else
    echo "  (no summary yet; the first poll writes it)"
  fi
  echo
  local log
  log=$(latest_log)
  if [ -n "${log:-}" ]; then
    echo "== tail -20 $log =="
    tail -20 "$log" | tr '\r' '\n' | tail -20
  else
    echo "== no logs/queue_*.log yet =="
  fi
  echo
  echo "state : $STATE"
  echo "more  : pgrep -af run_sweep.R   # the masters on this login node"
}

# ── stop mode ─────────────────────────────────────────────────────────
stop_mode() {
  local confirm=${1:-}
  echo "== would stop the QUEUE only (masters and SLURM jobs are left alone) =="
  if tmux has-session -t "=$SESSION" 2>/dev/null; then
    echo "  tmux session : $SESSION (running)"
  else
    echo "  tmux session : $SESSION (absent)"
  fi
  local pids others
  pids=$(queue_pids_mine | tr '\n' ' ')
  others=$(queue_pids | tr '\n' ' ')
  echo "  queue pid(s) : ${pids:-(none)}   (on $STATE_DIR/state.csv)"
  [ -n "${others// /}" ] && echo "  all queue pids: $others   (only the ones above are stopped)"
  echo "  masters      : $(pgrep -u "$USER" -f '[-]-file=[^ ]*run_sweep[.]R' 2>/dev/null | wc -l) run_sweep.R process(es), untouched"

  if [ "$confirm" != "--confirm" ]; then
    echo
    echo "dry run. Re-run with --confirm to stop the queue:"
    echo "  exec/run_queue_launch.sh stop --confirm"
    return 0
  fi

  echo
  echo "== stopping =="
  # TERM, not KILL: the loop writes state.csv atomically and a clean
  # exit leaves the file consistent. A restart loses no work in either case.
  if [ -n "${pids// /}" ]; then
    # shellcheck disable=SC2086
    kill -TERM $pids && echo "sent TERM to $pids"
    sleep 5
  fi
  tmux kill-session -t "=$SESSION" 2>/dev/null && echo "tmux session $SESSION killed"
  echo "queue processes left: $(queue_pids | wc -l)"
  echo "masters still running (by design): $(pgrep -u "$USER" -f '[-]-file=[^ ]*run_sweep[.]R' 2>/dev/null | wc -l)"
  echo "restart with: exec/run_queue_launch.sh -- <same args>"
}

# ── argument handling ─────────────────────────────────────────────────
case "${1:-}" in
  status) status_mode; exit 0 ;;
  stop)   shift; stop_mode "${1:-}"; exit $? ;;
  -h|--help) usage ;;
esac

if [ $# -ge 1 ]; then
  [ "$1" = "--" ] || die "queue arguments must follow '--'"
  shift
fi
# `--state=<path>` and `--state <path>` are one argument in two forms.
# The path check below, the process guard and `stop` read the second
# form, so the `=` form is rewritten here.
QUEUE_ARGS=()
for a in "$@"; do
  case "$a" in
    --state=*) QUEUE_ARGS+=(--state "${a#--state=}") ;;
    *)         QUEUE_ARGS+=("$a") ;;
  esac
done
# The R process always receives the state path. `queue_pids_mine` and
# `stop --confirm` find a running queue by these two words in its
# argument list. Without them the second-queue guard passes, two queues
# read one state file, and every row is submitted twice.
case " ${QUEUE_ARGS[*]-} " in
  *" --state "*) ;;
  *) QUEUE_ARGS+=(--state "$STATE_DIR/state.csv") ;;
esac
# The site of the masters is the `--site` or `--site-file` in the
# arguments, else LOOBENCH_SITE_FILE as an absolute `--site-file`, else
# LOOBENCH_SITE. If none is set, the launcher stops. The site goes on the
# command line, because a tmux session can start with the environment of
# the tmux server.
HAS_SITE=0
for a in ${QUEUE_ARGS[@]+"${QUEUE_ARGS[@]}"}; do
  case "$a" in --site|--site=*|--site-file|--site-file=*) HAS_SITE=1 ;; esac
done
if [ "$HAS_SITE" = "0" ]; then
  if [ -n "${LOOBENCH_SITE_FILE:-}" ]; then
    [ -z "${LOOBENCH_SITE:-}" ] \
      || die "LOOBENCH_SITE and LOOBENCH_SITE_FILE are both set; unset one, or give --site or --site-file"
    [ -f "$LOOBENCH_SITE_FILE" ] || die "LOOBENCH_SITE_FILE not found: $LOOBENCH_SITE_FILE"
    SITE_FILE_ABS="$(cd "$(dirname "$LOOBENCH_SITE_FILE")" && pwd)/$(basename "$LOOBENCH_SITE_FILE")"
    QUEUE_ARGS+=(--site-file "$SITE_FILE_ABS")
    echo "site: no --site in the arguments; added --site-file $SITE_FILE_ABS"
  elif [ -n "${LOOBENCH_SITE:-}" ]; then
    QUEUE_ARGS+=(--site "$LOOBENCH_SITE")
    echo "site: no --site in the arguments; added --site $LOOBENCH_SITE"
  else
    die "no site: give --site or --site-file after '--', or set LOOBENCH_SITE or LOOBENCH_SITE_FILE"
  fi
fi

command -v tmux >/dev/null 2>&1 || die "tmux is not on the PATH"
[ -d "$LOOBENCH_DIR" ] || die "LOOBENCH_DIR does not exist: $LOOBENCH_DIR"
[ -f "$LOOBENCH_DIR/exec/run_queue.R" ] \
  || die "$LOOBENCH_DIR/exec/run_queue.R not found (copy the package tree first)"
[ -f "$LOOBENCH_DIR/exec/run_sweep_launch.sh" ] \
  || die "$LOOBENCH_DIR/exec/run_sweep_launch.sh not found (copy the package tree first)"

# ── guard: one queue only ─────────────────────────────────────────────
if tmux has-session -t "=$SESSION" 2>/dev/null; then
  echo "run_queue_launch.sh: tmux session '$SESSION' already exists." >&2
  echo "  attach : tmux attach -t $SESSION" >&2
  echo "  status : exec/run_queue_launch.sh status" >&2
  echo "  stop   : exec/run_queue_launch.sh stop --confirm" >&2
  exit 3
fi
RUNNING=$(queue_pids_mine | tr '\n' ' ')
if [ -n "${RUNNING// /}" ]; then
  echo "run_queue_launch.sh: a run_queue.R process already uses $STATE_DIR/state.csv (pid $RUNNING)." >&2
  echo "  Two queues on one state.csv double-submit every row." >&2
  echo "  stop it first: exec/run_queue_launch.sh stop --confirm" >&2
  exit 4
fi
OTHERS=$(queue_pids | tr '\n' ' ')
if [ -n "${OTHERS// /}" ]; then
  echo "note: other run_queue.R process(es) run on a different state file (pid $OTHERS); their worker caps add up."
fi
case " ${QUEUE_ARGS[*]} " in
  *" --state $STATE_DIR/state.csv "*|*" --state $STATE "*) ;;
  *) die "the --state argument must be $STATE_DIR/state.csv or $STATE (LOOBENCH_QUEUE_DIR=$STATE_DIR); the guard compares that path" ;;
esac

# ── launch ────────────────────────────────────────────────────────────
mkdir -p "$LOOBENCH_DIR/logs" "$LOOBENCH_DIR/$STATE_DIR"
LOG="logs/queue_$(date +%Y%m%d_%H%M%S).log"

# Run the shell setup before tmux, so a new tmux server inherits the
# environment. The same setup runs inside the session, so an existing
# server with another environment cannot break the queue. The script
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
# tmux session would run the queue and its masters on this machine.
if ! command -v sbatch >/dev/null 2>&1 && [ "${LOOBENCH_SKIP_SLURM_CHECK:-0}" != "1" ]; then
  die "no 'sbatch' on the PATH: this launcher runs on the login node of a SLURM cluster.
  To run here on purpose: LOOBENCH_SKIP_SLURM_CHECK=1"
fi

ARGS_Q=""
[ ${#QUEUE_ARGS[@]} -gt 0 ] && ARGS_Q=$(printf ' %q' "${QUEUE_ARGS[@]}")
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
echo \"== run_queue $SESSION on \$(hostname) \$(date)\" | tee -a $LOG_Q; \
Rscript exec/run_queue.R$ARGS_Q 2>&1 | tee -a $LOG_Q; rc=\$?; \
echo \"EXIT=\$rc\" | tee -a $LOG_Q"

tmux new-session -d -s "$SESSION" bash -c "$INNER" || die "tmux new-session failed"
sleep 1
tmux has-session -t "=$SESSION" 2>/dev/null \
  || die "the tmux session stopped at once; read $LOOBENCH_DIR/$LOG"

echo "launched run_queue.R in tmux session '$SESSION'"
echo "  args    : ${QUEUE_ARGS[*]}"
echo "  attach  : ssh $(hostname) -t 'tmux attach -t $SESSION'"
echo "  log     : $LOOBENCH_DIR/$LOG"
echo "  state   : $STATE"
echo "  summary : $SUMMARY"
echo "  status  : exec/run_queue_launch.sh status   # summary.md + log tail"
echo "  stop    : exec/run_queue_launch.sh stop --confirm   # the queue, not the masters"
