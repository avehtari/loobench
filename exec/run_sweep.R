#!/usr/bin/env Rscript
## run_sweep.R --- the single sweep CLI.
##
## One master for every model class and every method. It resolves
## `(cells x methods)` through the two
## registries, sizes the SLURM pool, writes the sweep manifest, dispatches
## `run_task()` through `dispatch_with_respawn()` and assembles the
## per-rep files.
##
## Usage:
##   Rscript exec/run_sweep.R --models <ids|all> --methods <ids|headline|reference>
##     --S 4000 --reps 100 [--reps-from 1] [--tag <suffix>] [--root refs_loobench]
##     [--workers N --batch-size B --time HH:MM:SS --mem 8G --cpus 4 --job-name J]
##     [--site cluster|local] [--controls-file F] [--cmdstan PATH]
##     [--test] [--dry-run] [--manifest-row K] [--allow-reduced-reps]
##     [--keep-ckpts] [--keep-draws] [--ij-mcse] [--sig-figs N] [--cells-file cells.R]
##     [--methods-file methods.R]
##
## Exit status:
##
##   0  every requested rep is on disk (or `--dry-run` / `--test` passed)
##   1  a task failed, the dispatch itself raised, nothing completed, or
##      `--test` saw a schema violation. The sweep is broken (an
##      unfinished sweep exits 2)
##   2  PARTIAL: no task failed, but reps are still missing. The
##      `INCOMPLETE:` line says how many. Re-run the same command to
##      resume. `tools/cluster_runs_summary.sh` shows it as `FAIL(2)`.
##
## Storage (the `/home` space quota and the `/scratch` inode quota). The
## results root is on `/scratch/$USER`, through the symlink that
## `make setup-remote` creates. `/home` holds code and master logs. The
## sweep prunes fold checkpoints when it assembles each rep, during
## dispatch and again after it. The largest cells write 1000 folds x 100
## reps of one-row files, and the `/scratch` quota limits inodes, not bytes.
## `--keep-ckpts` turns the pruning off; use it only for a short
## debugging sweep.
##
## Flag behavior that the flag names do not show:
##
##   --methods reference  each cell's `reference$method`, at the cell's
##                        `reference$S` (16000 on every cell, the
##                        canonical reference S).
##                        Composites expand to their components. The sweep
##                        ignores a `--S` that is not 16000 for those
##                        cells and reports a warning. The canonical S is
##                        a methodology constant and no launch option.
##   --methods headline   `resolve_methods("headline", spec)` per cell, so
##                        two cells of one launch can run different method
##                        sets (a cell without the Stan program of an
##                        integrated method drops that method).
##   --cells-file F       read the cells of the cells file F
##                        (`read_cells()`) before the other flags are
##                        read, so `--models` can name its cells and
##                        `--models all` includes them. The file is R
##                        code that assigns a list of `model_entry()`
##                        results to `cells`. The entries go to the
##                        daemons with the task runtime; the sweep
##                        manifest records each user entry, the file
##                        and its md5.
##   --methods-file F     read the methods of the methods file F
##                        (`read_methods()`) before the script reads the
##                        other flags, so `--methods` can name its ids
##                        and `--config <id>.<key>=<value>` can patch
##                        their configuration. The file is R code that
##                        assigns a list of `method_entry()` results to
##                        `methods`. The flag only registers the
##                        methods: a user method runs when `--methods`
##                        names its id, as a built-in method does. The
##                        keyword `headline` selects the built-in
##                        methods only.
##                        The entries go to the daemons with the task
##                        runtime, so only the master reads the file;
##                        the sweep manifest records each definition
##                        with the digest of its estimator, and a resume
##                        with another definition of the same id stops.
##                        A job script and the tmux launcher run the
##                        master in the package directory, so give an
##                        absolute path for a file outside it.
##   --manifest-row K     row K of `inst/manifest/sweeps.csv` fills
##                        models / methods / S / reps / tag. A flag on the
##                        command line has priority (`--tag` too). A row whose
##                        `ij_mcse` column is TRUE also turns `--ij-mcse`
##                        on, so the IJ rows of the manifest need no
##                        second flag on the launch line. A row with a
##                        `sig_figs` value sets `--sig-figs` the same way.
##   --ij-mcse            run `cvbridge` with the covariance-aware IJ
##                        cell-total MCSE:
##                        `runtime$config$cvbridge$ij_mcse = TRUE`, merged
##                        into whatever config patch is already there.
##                        The method then needs every fold of the rep in
##                        one task (`.lb_needs_all_folds()`). The plan is
##                        one task per rep, and the sweep ignores an
##                        explicit `--batch-size`. A split rep sums a
##                        length-S influence vector over part of the
##                        folds and gives a plausible number with no
##                        sign that it is wrong. Each rep writes
##                        `<cell>_rep<NNN>_ij.rds`; the summary reports
##                        `ij_sidecars = n/reps`, and a `--test` run
##                        whose rep has no sidecar exits 1.
##   --sig-figs N         write N significant figures into every CSV of
##                        every fit of the sweep, overriding the cell's
##                        registry value. The flag is absent by default:
##                        without it, every fit uses the registry value of
##                        its cell. The CmdStan default
##                        is 6. The override goes to the daemons as `runtime$sampling`
##                        (the full sampler list, already resolved by
##                        `sampling_for(cell, S)`), because
##                        `R/master.R::run_task_on_daemon()` prefers that
##                        list over its own `sampling_for()` call. A
##                        sampler list is a per-cell object, so with this
##                        flag the dispatch groups are per (S, cell)
##                        instead of per S: a multi-cell sweep then runs
##                        one dispatch per cell, in sequence. Use the
##                        flag on one cell at a time.
##   --keep-ckpts         keep a rep's `<cell>_rep<NNN>_folds/` checkpoint
##                        directory when the rep is assembled. By
##                        default the sweep deletes it, as late as
##                        possible and only after it reads the per-rep
##                        file back with `n_folds` rows. Keeping them costs
##                        one inode per fold per rep for the whole
##                        sweep, and a large sweep can use up the
##                        `/scratch` inode quota.
##   --keep-draws         keep the per-draw values: each rep also writes
##                        `<cell>_rep<NNN>_draws.rds` (`R/draws.R`) with
##                        the held-out log-likelihood of every fold at the
##                        full-fit draws and, where `brute` runs, at the
##                        fold-refit draws with its two bounds. One file
##                        per rep of 8 S n_folds bytes, twice that with
##                        `brute` (34 MB per matrix for 262 folds at
##                        S = 16000). The fold checkpoints hold the same
##                        values until the rep is assembled. A rep that
##                        was assembled before the launch gets no
##                        sidecar. A rep whose checkpoints have no draws
##                        (resumed from a launch without the flag) gets
##                        no sidecar, and its checkpoints stay; a launch
##                        without the flag prunes them.
##   --allow-reduced-reps permits `--reps < 100`. Without it the sweep
##                        refuses to start. A reduced-rep sweep needs the
##                        user's explicit permission, because a 20-rep
##                        sweep can leave a method's results
##                        incomplete. `--test`
##                        carries its own rep count and does not need
##                        the flag.
##   --site S             where the daemons run: `local` (this machine),
##                        a built-in site such as `cluster` (SLURM daemons). Default:
##                        `LOOBENCH_SITE_FILE` or `LOOBENCH_SITE` (both
##                        set is an error), else `local`.
##                        `exec/run_sweep_launch.sh` and
##                        `exec/run_queue.R` always pass a site.
##   --site-file F        SLURM daemons with the `site_entry()` of the R
##                        file F (`read_site()`); for a cluster other
##                        than the built-in sites. Not together with
##                        `--site`. Without a site flag and a site
##                        variable, a local sweep
##                        (also `--test`, also `--dry-run`) stops on a
##                        machine that has `sbatch` when the process is
##                        not inside a SLURM job (a login node).
##   --test               reps 1, S 400, the first fold batch only, and
##                        `--site local` unless `--site` is given. Prints
##                        the schema report and exits non-zero on a
##                        violation. Run this before every sweep whose
##                        code changed.
##   --dry-run            builds the tasks, prints the plan and the
##                        CPU-min claim, and writes the sweep manifest
##                        into a temporary root. A dry run that skips
##                        the write path proves nothing.
##
## Defaults: `--time` / `--mem` / `--cpus` are the maximum over the
## selected cells' registry `resources` field; `--workers` is
## `min(n_tasks, 150)`: never more daemons than tasks. On an empty
## cluster 150 is a floor and not a ceiling.
##
## The flag table, the parser and the planning functions are package
## code (`R/sweep_cli.R`), tested by `tests/testthat/test-run-sweep-args.R`.

## ── Main ──────────────────────────────────────────────────────────────

if (!exists("LB_SOURCING_FOR_TEST")) {

  options(loobench.root = ".")
  suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
  dev <- lb_load_dev_deps()

  argv <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% argv || !length(argv)) {
    cat(LB_SWEEP_USAGE, "\n", sep = "")
    quit(status = if (length(argv)) 0L else 2L)
  }

  ## User cells and user methods first: the parser checks `--models`
  ## against the cells, and it resolves the ids of `--methods` and the
  ## `--config` patches against the method set of this process.
  user_cells <- lb_register_cells_arg(argv)
  user_methods <- lb_register_methods_arg(argv)
  cfg  <- lb_config()
  args <- parse_sweep_args(argv, root_default = cfg$refs_root,
                           site_default = cfg$site)
  args$user_cells <- user_cells
  args <- lb_methods_file_arg(args, user_methods)
  res <- .lb_run_sweep_args(args, pkg_dir = ".", dev = dev)
  quit(status = res$exit_status)
}
