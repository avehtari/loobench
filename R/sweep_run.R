## sweep_run.R --- run one sweep from resolved arguments.
##
## `.lb_run_sweep_args()` is the body of a sweep: banner, sweep manifest,
## tasks, the mixed-schema stop, dispatch, assembly, summary. It takes
## the argument list of `parse_sweep_args()` and returns an
## `lb_sweep_result`; `exec/run_sweep.R` turns that into an exit status.

## The summary lines of the per-draw IJ sidecar (`ij_draws = TRUE`).
## Pure, so the tests call it. `found` files of `expected` over `n_cells`
## cells. A missing file is a schema violation in `--test` and a warning
## otherwise. No line when no cell runs such a method.
#' @noRd
.lb_ijdraws_report <- function(found, expected, n_cells, test, ids) {
  out <- list(lines = character(0), violation = FALSE)
  if (n_cells < 1L) return(out)
  out$lines <- sprintf("[schema] ijdraws_sidecars = %d/%d over %d cell(s)",
                       found, expected, n_cells)
  if (found >= expected) return(out)
  hint <- paste0("see the daemon log (\"ijdraws: records missing\" or ",
                 "\"was not written\")")
  if (isTRUE(test)) {
    out$lines <- c(out$lines, sprintf(paste0(
      "[schema] VIOLATION: the --test found %d of %d per-draw IJ ",
      "sidecar(s) (_ijdraws.rds) for %s; %s."), found, expected,
      paste(ids, collapse = ", "), hint))
    out$violation <- TRUE
  } else {
    out$lines <- c(out$lines, sprintf(
      "WARNING: %d rep(s) have no per-draw IJ sidecar; %s.",
      expected - found, hint))
  }
  out
}

## @param args the list of `parse_sweep_args()`.
## @param pkg_dir package source directory; the daemons load it.
## @param dev result of `lb_load_dev_deps()`, for the banner.
#' @noRd
.lb_run_sweep_args <- function(args, pkg_dir = ".", dev = NULL) {
  ## A site file of the command line gives the site name and entry.
  args <- lb_site_file_arg(args)
  ## A local sweep on a login node stops here, also in a dry run
  ## (`.lb_login_node_site_msg()`, R/sweep_cli.R).
  msg <- .lb_login_node_site_msg(args$site, args$site_source)
  if (!is.null(msg)) stop(sprintf("run_sweep: %s", msg), call. = FALSE)
  lb_check_ij_draws(args$config, args$ij_mcse)
  if (!is.na(args$cmdstan) && nzchar(args$cmdstan))
    cmdstanr::set_cmdstan_path(args$cmdstan)

  plan    <- .lb_plan_sweep_args(args)
  git_sha <- lb_git_sha(pkg_dir)
  rep_ids <- plan$rep_ids

  ## ── Banner ────────────────────────────────────────────────────────
  ## Status scripts parse these `key = value` lines out of the log.
  ## Keep the key names stable.
  lb_log("\u2500\u2500 sweep settings \u2500\u2500")
  ## `lb_sweep_banner_lines()` builds the lines, so the tests can check
  ## them. `%s` on a whole line, never the line as a format string: a
  ## value may contain a `%`.
  for (ln in lb_sweep_banner_lines(args, plan)) lb_log("%s", ln)
  lb_log("  git_sha = %s", git_sha)
  lb_log("  posterior = %s",
         tryCatch(as.character(utils::packageVersion("posterior")),
                  error = function(e) "unknown"))
  lb_log("  cmdstan = %s",
         tryCatch(cmdstanr::cmdstan_path(), error = function(e) "unknown"))
  ## Loaded from a source checkout (TRUE) or installed (FALSE). An R
  ## caller passes no `dev`; the loaded namespaces then give the answer.
  if (!length(dev))
    dev <- vapply(names(.lb_dev_dep_dirs()), function(p)
      requireNamespace("pkgload", quietly = TRUE) &&
        isTRUE(tryCatch(pkgload::is_dev_package(p), error = function(e) FALSE)),
      logical(1))
  lb_log("  dev_deps = %s", paste(sprintf("%s=%s", names(dev), dev), collapse = " "))
  ## The source commit of each checkout; the same values go into every
  ## `_sweep_manifest.json` of this sweep.
  dev_src <- .lb_dev_dep_sources()
  lb_log("  dev_dep_sha = %s", paste(sprintf("%s=%s", names(dev_src), dev_src), collapse = " "))
  lb_log("\u2500\u2500 cells \u2500\u2500")
  lb_log("%-22s %6s %6s %6s %6s %6s  %s", "cell", "S", "folds", "batch",
         "tasks", "cost", "methods")
  for (cl in plan$cells)
    lb_log("%-22s %6d %6s %6d %6d %6s  %s", cl$id, cl$S,
           if (is.na(cl$n_folds)) "?" else format(cl$n_folds),
           cl$batch_size, cl$tasks, cl$cost,
           paste(cl$methods, collapse = ","))
  for (note in plan$notes) lb_log("NOTE: %s", note)
  for (w in c(args$warnings, plan$warnings)) lb_log("WARNING: %s", w)
  ## Inode count (a scratch file system can have an inode quota). It is
  ## printed before anything is written. Thus a tree that is already near
  ## the quota shows in the first screen of the log, not three hours later
  ## as a "cannot open the connection" error on a daemon.
  inodes <- lb_ckpt_inodes(args$root)
  lb_log("  ckpt_files = %d under %s (1 inode each)",
         inodes$n, args$root)
  if (inodes$warn)
    lb_log(paste0("WARNING: %d fold checkpoint file(s) under %s exceed the ",
                  "%d threshold. Check the inode quota of the file system before ",
                  "launching, and let this sweep prune as it goes (do not ",
                  "pass --keep-ckpts). Assembled but unpruned reps can be ",
                  "reclaimed by re-running the same command."),
           inodes$n, args$root, inodes$warn_at)
  lb_log("  keep_ckpts = %s", args$keep_ckpts)
  lb_log("  keep_draws = %s", isTRUE(args$keep_draws))
  if (any(plan$week_long))
    lb_log("NOTE: week-long cell(s): %s (inst/manifest/README.md cost basis)",
           paste(names(plan$week_long)[plan$week_long], collapse = ","))
  ## The CPU-minute claim of the pool, for a comparison with the
  ## per-user limit of the cluster (for example `GrpTRESRunMins`).
  if (!identical(args$site, "local"))
    lb_log("budget: %d workers x %d cpus x %.0f min = %.0f CPU-min",
           plan$workers, plan$cpus, plan$walltime_min, plan$claim_cpu_min)

  ## ── Results root and the sweep manifest ───────────────────────────
  ## A dry run writes into a temporary root through the same code path
  ## (a dry run must not skip the write). It reads the real root: the
  ## resume checks, the task list and the mixed-column-set check then
  ## report the work that is left and stop where the launch would stop.
  root_eff <- if (args$dry_run) file.path(tempdir(), "lb_dry_run") else args$root
  if (args$dry_run) lb_log("dry run: writing the sweep manifest into %s", root_eff)

  ## A directory that already holds output made with other sampler
  ## settings is not resumed: the check runs before any manifest is
  ## rewritten (`lb_sampler_conflict()`, R/sweep_sampler.R). It only
  ## reads, so it reads the real root also in a dry run: a dry run must
  ## stop where the launch would stop.
  conflicts <- unlist(lapply(plan$cells, function(cl)
    lb_sampler_conflict(resume_dir_for(cl$spec, cl$S, args$tag, root = args$root),
                        cl$id, cl$S, lb_cell_sampler(args, cl))))
  if (length(conflicts)) {
    for (m in conflicts) lb_log("ERROR sampler: %s", m)
    stop(sprintf(paste0("run_sweep: %d cell(s) would resume with other sampler ",
                        "settings; nothing was written or dispatched"),
                 length(conflicts)), call. = FALSE)
  }
  ## A cell whose base program declares a `cholesky_factor_corr`
  ## parameter runs with `sig_figs = 18` (`LB_SIG_FIGS_CHOLESKY`). An
  ## explicit lower value wins; the methods that read the draws back
  ## then stop in `unconstrain_draws()`, so the launch says so.
  chol_cells <- Filter(function(cl)
    .lb_cell_has_cholesky_corr(resolve_model(cl$spec)), plan$cells)
  chol_sig <- vapply(chol_cells, function(cl)
    suppressWarnings(as.integer(lb_cell_sampler(args, cl)$sig_figs %||%
                                  NA_integer_)), integer(1))
  for (i in which(!is.na(chol_sig) & chol_sig < LB_SIG_FIGS_CHOLESKY))
    lb_log(paste0("WARNING sig_figs: %s has a cholesky_factor_corr parameter ",
                  "and runs with sig_figs = %d; %d digits are needed to read ",
                  "the draws back, and unconstrain_draws() stops below that"),
           chol_cells[[i]]$id, chol_sig[[i]], LB_SIG_FIGS_CHOLESKY)
  ## The same rule for the development checkouts that the cell's methods
  ## call (`dev_deps` in the method registry, `lb_dev_dep_conflict()`).
  dep_checks <- lapply(plan$cells, function(cl)
    lb_dev_dep_conflict(resume_dir_for(cl$spec, cl$S, args$tag, root = args$root),
                        cl$id, cl$methods, dev_src))
  for (w in unlist(lapply(dep_checks, `[[`, "warning"))) lb_log("WARNING dev_deps: %s", w)
  dep_errors <- unlist(lapply(dep_checks, `[[`, "error"))
  if (length(dep_errors)) {
    for (m in dep_errors) lb_log("ERROR dev_deps: %s", m)
    stop(sprintf(paste0("run_sweep: %d cell(s) would resume with another commit ",
                        "of a development checkout; nothing was written or dispatched"),
                 length(dep_errors)), call. = FALSE)
  }
  ## The same rule applies to a user method: the sweep manifest records
  ## the definition of every user method of the directory, and a resume
  ## with another definition under the same id stops
  ## (`lb_user_method_conflict()`).
  um_checks <- lapply(plan$cells, function(cl)
    lb_user_method_conflict(resume_dir_for(cl$spec, cl$S, args$tag, root = args$root),
                            cl$id, cl$methods, args$user_methods))
  for (i in unlist(lapply(um_checks, `[[`, "info"))) lb_log("methods: %s", i)
  um_errors <- unlist(lapply(um_checks, `[[`, "error"))
  if (length(um_errors)) {
    for (m in um_errors) lb_log("ERROR methods: %s", m)
    stop(sprintf(paste0("run_sweep: %d cell(s) would resume with another ",
                        "definition of a user method; nothing was written or ",
                        "dispatched"), length(um_errors)), call. = FALSE)
  }
  ## The same rule for the tail rule of moment matching: it changes the
  ## values of every fold where MM runs, so one sweep directory holds
  ## the output of one rule (`lb_mm_tail_conflict()`).
  mm_errors <- unlist(lapply(plan$cells, function(cl)
    lb_mm_tail_conflict(resume_dir_for(cl$spec, cl$S, args$tag, root = args$root),
                        cl$id, cl$methods, args$config)$error))
  if (length(mm_errors)) {
    for (m in mm_errors) lb_log("ERROR tail_reff: %s", m)
    stop(sprintf(paste0("run_sweep: %d cell(s) would resume with another ",
                        "moment-matching tail rule; nothing was written or ",
                        "dispatched"), length(mm_errors)), call. = FALSE)
  }
  ## The same rule for the finite-sample cap of the truncGPD fields
  ## (`lb_truncgpd_cap_conflict()`).
  cap_errors <- unlist(lapply(plan$cells, function(cl)
    lb_truncgpd_cap_conflict(resume_dir_for(cl$spec, cl$S, args$tag,
                                            root = args$root), cl$id)$error))
  if (length(cap_errors)) {
    for (m in cap_errors) lb_log("ERROR truncgpd_cap: %s", m)
    stop(sprintf(paste0("run_sweep: %d cell(s) would resume truncGPD output of ",
                        "another cap rule; nothing was written or dispatched"),
                 length(cap_errors)), call. = FALSE)
  }

  dirs <- list()
  ## `dirs` is where this launch writes; `read_dirs` is what it reads.
  ## The two differ in a dry run only.
  read_dirs <- list()
  for (cl in plan$cells) {
    d <- resume_dir_for(cl$spec, cl$S, args$tag, root = root_eff)
    read_dirs[[cl$id]] <- resume_dir_for(cl$spec, cl$S, args$tag,
                                         root = args$root)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    ## The records of the methods whose output already is in the
    ## directory stay in the manifest, so a later launch still finds
    ## the tail rule and the user methods behind those columns
    ## (`lb_sweep_carry_records()`).
    write_sweep_manifest(d, lb_sweep_carry_records(
                              read_dirs[[cl$id]],
                              lb_sweep_manifest_entry(args, plan, cl,
                                                         rep_ids)),
                         git_sha, dev_deps = dev_src)
    dirs[[cl$id]] <- d
    lb_log("manifest: %s", file.path(d, "_sweep_manifest.json"))
  }

  ## ── Tasks ─────────────────────────────────────────────────────────
  ## `build_tasks()` takes one method set, one batch size and one S. All
  ## three are per-cell here (`headline` resolves differently per cell,
  ## `reference` changes S). So it is called once per cell and the
  ## frames are stacked. `task_id` is renumbered so it stays unique.
  runtime_common <- list(
    ## `site` is the name; `site_def` the site entry of a site file
    ## (NULL for a built-in name). The master rebuilds the cluster
    ## config from them after a controls-file change.
    site = args$site, site_def = args$site_def, job_name = plan$job_name,
    time = plan$time, mem = plan$mem, cpus = plan$cpus,
    max_attempts = 10L, margin_factor = 1.3,
    respawn_interval_sec = 30L, idletime_ms = 600000L,
    daemon_walltime_min_ms = 1800000L,
    cancel_batch = 20L, cancel_interval_sec = 30,
    ## Progressive assembly + pruning in the master's poll loop
    ## (an inode quota of the file system). Only `--keep-ckpts` keeps the
    ## fold checkpoints.
    assemble = TRUE, remove_ckpts = !isTRUE(args$keep_ckpts),
    ## `--keep-draws`: the daemons put the per-draw values on the fold
    ## checkpoints, and the assembly writes the draws sidecar (R/draws.R).
    keep_draws = isTRUE(args$keep_draws),
    pkg_dir = normalizePath(pkg_dir),
    setup_expr = daemon_setup_expr(normalizePath(pkg_dir)),
    cmdstan = if (is.na(args$cmdstan)) NULL else args$cmdstan,
    batch_size = if (is.na(args$batch_size)) NULL else args$batch_size,
    ## `--ij-mcse` is passed as a method config patch. It is the one
    ## documented runtime key that is a method parameter. `build_tasks()` reads it
    ## through `.lb_batch_size()` and the daemon reads it through
    ## `.lb_task_entries()`, so the plan, the tasks and the worker
    ## cannot disagree about the fold set of a rep. `--config` patches
    ## are passed the same way.
    config = lb_ij_config(args$config, args$ij_mcse),
    ## The user cells (model_entry() objects) of this sweep: every daemon
    ## registers them before it resolves a task's cell
    ## (`run_task_on_daemon()`). Empty for built-in cells.
    cells = args$user_cells %||% list(),
    ## The user methods of this sweep (method_entry() objects with their
    ## `estimate` function); every daemon registers them before it runs
    ## the methods of a fold. Empty for built-in methods.
    methods = args$user_methods %||% list(),
    ## The sampler settings of the launch other than S (R/sweep_sampler.R);
    ## NULL keeps every cell's own sampler.
    sampler_patch = args$sampler_patch)

  task_frames <- lapply(plan$cells, function(cl)
    build_tasks(cells = cl$id, methods = cl$methods, rep_ids = rep_ids,
                batch_size = if (is.na(args$batch_size)) NULL else args$batch_size,
                root = args$root, S = cl$S, tag = args$tag,
                runtime = runtime_common, resume = TRUE))
  tasks <- do.call(rbind, unname(task_frames))
  if (nrow(tasks)) tasks$task_id <- seq_len(nrow(tasks))
  ## `--test` keeps the first fold batch of each (cell, rep).
  if (args$test && nrow(tasks))
    tasks <- tasks[!duplicated(tasks[c("cell", "rep_id")]), , drop = FALSE]
  lb_log("tasks to run: %d (planned %d%s)", nrow(tasks), plan$n_tasks,
         if (args$test) "; smoke test: the first fold batch of each rep only"
         else if (nrow(tasks) < plan$n_tasks) "; the difference is work already on disk"
         else "")

  ## ── Mixed column sets ─────────────────────────────────────────────
  ## Stop before any SLURM job when a cell would get new reps next to
  ## done per-rep files of another column set (`lb_mixed_schema_msg()`).
  mixed <- unlist(lapply(plan$cells, function(cl) {
    n_todo <- if (nrow(tasks)) length(unique(tasks$rep_id[tasks$cell == cl$spec$id])) else 0L
    lb_mixed_schema_msg(cl$id, read_dirs[[cl$id]],
                        .lb_sw_task_columns(cl$methods, cl$id)$columns,
                        cl$n_folds, n_todo)
  }))
  if (length(mixed)) {
    for (m in mixed) lb_log("ERROR mixed column sets: %s", m)
    stop(sprintf("run_sweep.R: %d cell(s) would get two column sets; nothing was dispatched (see the ERROR lines above)",
                 length(mixed)))
  }

  if (args$dry_run) {
    ok <- vapply(dirs, function(d) file.exists(file.path(d, "_sweep_manifest.json")),
                 logical(1))
    lb_log("dry run: %d/%d manifest file(s) written, %d task(s) built",
           sum(ok), length(ok), nrow(tasks))
    ## Print what was written. The dry run tests the write path, so the
    ## result must be visible in the log.
    first <- file.path(dirs[[1L]], "_sweep_manifest.json")
    if (file.exists(first)) {
      lb_log("dry run: %s", first)
      cat(paste0("  ", readLines(first, warn = FALSE)), sep = "\n")
    }
    lb_log("dry run: nothing was dispatched; to start the sweep, run again without --dry-run (in R: dry_run = FALSE)")
    return(.lb_sweep_result(args, plan, dirs, rep_ids, status = if (all(ok)) 0L else 1L, dry_run = TRUE))
  }

  ## ── Dispatch ──────────────────────────────────────────────────────
  ## `run_task_on_daemon()` derives the sampler from `runtime$S`, so one
  ## dispatch carries one S. Cells are grouped by S (one group unless a
  ## reference sweep mixes cells whose `reference$S` differ).
  ##
  ## `--sig-figs` sends a ready sampler list instead
  ## (`lb_sampling_override()`), and that list is per cell, so the groups
  ## are per (S, cell) then. `lb_dispatch_keys()` is the one place that
  ## decides which of the two it is.
  S_of <- vapply(plan$cells, function(cl) cl$S, integer(1))
  names(S_of) <- names(plan$cells)
  if (!is.na(args$sig_figs))
    lb_log("--sig-figs %d: one dispatch per cell, sampler list sent as runtime$sampling",
           args$sig_figs)
  controls_file <- if (!is.na(args$controls_file)) args$controls_file
                   else master_controls_path(dirs[[1L]], plan$job_name)
  lb_log("controls file: %s", controls_file)

  n_fail <- 0L
  n_done_tasks <- 0L
  ## A dispatch that raises must still reach the assembly and the
  ## summary below. Each of these errors occurs: mirai loses the
  ## connection to its dispatcher and `daemons(0)` raises at exit;
  ## `launch_remote()` raises when `sbatch` is unavailable; the master
  ## runs out of memory in a long poll. Without this tryCatch the
  ## process stops at that point. The reps whose folds are on disk are
  ## then never assembled, and the log ends in the middle of a line.
  ## The operator cannot tell a broken sweep from a finished one. With
  ## the tryCatch, the sweep reports what it has and exits 1
  ## (`dispatch_error` adds to `n_fail`), the "needs a diagnosis" status.
  dispatch_error <- NULL
  if (nrow(tasks)) {
    groups <- split(seq_len(nrow(tasks)),
                    lb_dispatch_keys(tasks$cell, S_of, args$sig_figs))
    if (length(groups) > 1L)
      lb_log("dispatching %d group(s) in sequence: %s", length(groups),
             paste(names(groups), collapse = " "))
    for (g in names(groups)) {
      if (!is.null(dispatch_error)) break
      tg <- tasks[groups[[g]], , drop = FALSE]
      gk <- lb_dispatch_key_parts(g)
      runtime <- runtime_common
      runtime$S <- gk$S
      ## NULL without `--sig-figs`; the daemon then resolves
      ## `sampling_for(cell, runtime$S)` itself.
      runtime$sampling <- lb_sampling_override(gk$cell, runtime$S,
                                               args$sig_figs)
      if (!is.null(runtime$sampling))
        lb_log("  %s: sampling = chains %d, iter_sampling %d, sig_figs %d",
               gk$cell, as.integer(runtime$sampling$chains),
               as.integer(runtime$sampling$iter_sampling),
               as.integer(runtime$sampling$sig_figs))
      cluster_cfg <- cluster_config_for(site = args$site_def %||% args$site,
                                        job_name = plan$job_name,
                                        time = plan$time, mem = plan$mem,
                                        cpus = plan$cpus, runtime = runtime)
      ## The group label keeps the `S = <n>` token that the log reader
      ## greps; the cell is appended only when the key carries one.
      g_lbl <- if (is.na(gk$cell)) "" else sprintf(" (%s)", gk$cell)
      lb_log("\u2500\u2500 dispatch: S = %d%s, %d task(s), %d worker(s), site %s \u2500\u2500",
             gk$S, g_lbl, nrow(tg), plan$workers, args$site)
      t0 <- Sys.time()
      res <- tryCatch(
        dispatch_with_respawn(tasks = tg, worker_fn = run_task_on_daemon,
                              n_workers = plan$workers,
                              cluster_cfg = cluster_cfg,
                              controls_file = controls_file,
                              runtime = runtime),
        error = function(e) {
          dispatch_error <<- conditionMessage(e)
          lb_log("DISPATCH ERROR (group %s): %s", g, conditionMessage(e))
          lb_log("continuing to assembly and summary; the sweep will exit 1")
          NULL
        })
      wall <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      n_fail <- n_fail + as.integer(res$n_failed %||% 0L)
      n_done_tasks <- n_done_tasks + as.integer(res$n_done %||% 0L)
      lb_log(paste0("S = %d%s finished in %.1f min: %d done, %d failed, ",
                    "%d attempt(s), %d rep(s) assembled"),
             gk$S, g_lbl, wall, as.integer(res$n_done %||% 0L),
             as.integer(res$n_failed %||% 0L),
             as.integer(res$n_attempts %||% 0L),
             as.integer(res$n_assembled %||% 0L))
    }
    ## The master releases the pool also when the dispatch stopped part
    ## way. Daemons that stay connected to a master that is about to
    ## exit stay idle until `idletime` and keep their SLURM allocation.
    if (!is.null(dispatch_error))
      try(mirai::daemons(0), silent = TRUE)
  } else {
    lb_log("nothing to dispatch: every task is already complete on disk")
  }

  ## ── Assembly ──────────────────────────────────────────────────────
  ## The master already assembles and prunes each rep as it completes
  ## (`dispatch_with_respawn()`), to stay inside an inode quota of the
  ## file system. This pass assembles the reps that the master did not: reps
  ## that were complete before this launch started, reps of a group
  ## whose dispatch raised, and any rep whose assembly failed
  ## transiently. It is the same call with the same `remove_ckpts`, so
  ## the two paths cannot disagree about what a per-rep file contains.
  ##
  ## Only reps whose checkpoints are all present ([task_done()]) are
  ## assembled; an incomplete rep is left for the next launch to finish.
  n_assembled <- 0L
  for (cl in plan$cells) {
    d <- dirs[[cl$id]]
    nf <- cl$n_folds
    if (is.na(nf)) {
      lb_log("assemble %s: fold count unknown, skipped", cl$id)
      next
    }
    ## A method set that does not resolve here gives no columns, and
    ## `assemble_per_rep()` then applies its "every fold has the same
    ## column set" rule (`.lb_sw_task_columns()` logs the set once).
    cols <- .lb_sw_task_columns(cl$methods, cl$id)$columns
    for (r in rep_ids) {
      if (!task_done(d, cl$spec, r, nf)) next
      ok <- tryCatch({
        assemble_per_rep(d, cl$spec, r, nf, columns = cols,
                         remove_ckpts = !isTRUE(args$keep_ckpts),
                         keep_draws = isTRUE(args$keep_draws))
        TRUE
      }, error = function(e) {
        lb_log("assemble %s rep %d: %s (checkpoints kept)", cl$id, r,
               conditionMessage(e))
        FALSE
      })
      if (ok) n_assembled <- n_assembled + 1L
    }
  }
  lb_log("assembly: %d rep(s) complete on disk, keep_ckpts = %s", n_assembled,
         args$keep_ckpts)
  after <- lb_ckpt_inodes(args$root)
  lb_log("  ckpt_files = %d under %s after assembly (was %d at launch)",
         after$n, args$root, inodes$n)

  ## ── Summary ───────────────────────────────────────────────────────
  lb_log("\u2500\u2500 summary \u2500\u2500")
  lb_log("%-22s %10s %10s  %s", "cell", "reps_done", "requested", "dir")
  n_missing <- 0L
  rep_counts <- list()
  n_done_total <- 0L
  ij_missing <- 0L      # reps whose per-rep file is there and whose sidecar is not
  ij_total <- 0L        # sidecars found, over every cell
  ## The methods of the plan that write IJ terms: `--ij-mcse` (`cvbridge`)
  ## or `config$ij_mcse = TRUE` through `--config` or the registry.
  cfg_run <- lb_ij_config(args$config, args$ij_mcse) %||% list()
  ij_ids <- Filter(function(id) {
    e <- .lb_find_method(id)
    cf <- e$config %||% list()
    if (is.list(cfg_run[[id]])) cf <- utils::modifyList(cf, cfg_run[[id]])
    isTRUE(cf$ij_mcse)
  }, unique(unlist(lapply(plan$cells, `[[`, "methods"))))
  ij_on <- length(ij_ids) > 0L
  n_ij_cells <- 0L      # cells where an IJ method resolves
  ## The IJ methods that also write the per-draw IJ sidecar (`ij_draws`).
  ijd_ids <- Filter(function(id) {
    cf <- .lb_find_method(id)$config %||% list()
    if (is.list(cfg_run[[id]])) cf <- utils::modifyList(cf, cfg_run[[id]])
    isTRUE(cf$ij_draws)
  }, ij_ids)
  ijd_total <- 0L       # per-draw IJ sidecars found, over every cell
  n_ijd_cells <- 0L     # cells where such a method resolves
  for (cl in plan$cells) {
    d <- dirs[[cl$id]]
    ## A rep is done only with a per-rep file of the right row count and
    ## the `elpd_*` columns of the methods (`.lb_per_rep_ok()`, the
    ## master's own test). With an unknown fold count only the file's
    ## existence can be checked.
    ## A method set that does not resolve here gives no columns. No rep
    ## of the cell then counts as done: the files on disk cannot be
    ## compared with the methods of this sweep
    ## (`.lb_sw_task_columns()`).
    sc <- .lb_sw_task_columns(cl$methods, cl$id)
    have <- vapply(rep_ids, function(r) {
      p <- per_rep_path(d, cl$spec, r)
      if (!sc$ok) FALSE
      else if (is.na(cl$n_folds)) file.exists(p)
      else .lb_per_rep_ok(p, cl$n_folds, sc$columns)
    }, logical(1))
    done <- sum(have)
    n_done_total <- n_done_total + done
    n_missing <- n_missing + (length(rep_ids) - done)
    lb_log("%-22s %10d %10d  %s", cl$id, done, length(rep_ids), d)
    rep_counts[[cl$id]] <- done
    ## The IJ sidecar is the deliverable of an `--ij-mcse` sweep: the
    ## per-rep file carries the per-fold rows, and the rep-level IJ
    ## cell-total MCSE exists only in `<cell>_rep<NNN>_ij.rds`. A sweep
    ## that reports 100 reps and 0 sidecars has produced per-fold
    ## numbers and no IJ result, so the count is printed next to the rep
    ## count and not left to the reader of the daemon logs. A method
    ## resolves per cell, so a cell without an IJ method writes no
    ## sidecar and is not counted.
    if (length(intersect(ij_ids, cl$methods))) {
      n_ij_cells <- n_ij_cells + 1L
      has_ij <- vapply(rep_ids,
                       function(r) file.exists(ij_sidecar_path(d, cl$spec, r)),
                       logical(1))
      ij_total <- ij_total + sum(has_ij)
      ij_missing <- ij_missing + sum(have & !has_ij)
      lb_log("%-22s %10s ij_sidecars = %d/%d", cl$id, "", sum(has_ij),
             length(rep_ids))
      if (length(intersect(ijd_ids, cl$methods))) {
        n_ijd_cells <- n_ijd_cells + 1L
        n_d <- sum(vapply(rep_ids, function(r)
          file.exists(ij_draws_sidecar_path(d, cl$spec, r)), logical(1)))
        ijd_total <- ijd_total + n_d
        lb_log("%-22s %10s ijdraws_sidecars = %d/%d", cl$id, "", n_d,
               length(rep_ids))
      }
    }
  }

  ## Schema report (always printed; fatal only in `--test`).
  schema_ok <- TRUE
  for (cl in plan$cells) {
    s <- .lb_sample_frame(dirs[[cl$id]], cl$spec, rep_ids)
    if (is.null(s)) {
      lb_log("[schema] %s: no output to check", cl$id)
      schema_ok <- FALSE
      next
    }
    if (!isTRUE(assert_schema(s$df, cl$methods,
                              ctx = sprintf("%s (%s)", cl$id, basename(s$path)),
                              out_dir = dirs[[cl$id]])))
      schema_ok <- FALSE
  }

  ## The IJ part of the schema report. A smoke test is the one sweep
  ## that must have its sidecar: `--test` dispatches one rep, an
  ## `--ij-mcse` rep is one task with every fold in it, and `run_task()`
  ## writes the sidecar at the end of that task. No sidecar therefore
  ## means that the IJ path did not run. A smoke test must find this
  ## defect before a two-week sweep. It is a schema-style violation, so
  ## `--test` exits 1.
  if (ij_on && n_ij_cells > 0L) {
    lb_log("[schema] ij_sidecars = %d/%d over %d cell(s)", ij_total,
           length(rep_ids) * n_ij_cells, n_ij_cells)
    if (args$test && ij_total < length(rep_ids) * n_ij_cells) {
      lb_log(paste0("[schema] VIOLATION: the IJ --test found %d of %d ",
                    "%s_rep<NNN>_ij.rds sidecar(s). The rep ran without the ",
                    "IJ cell total; check that ij_mcse of %s reached the ",
                    "daemon (runtime$config) and that the task held every ",
                    "fold of the rep."),
             ij_total, length(rep_ids) * n_ij_cells,
             plan$cells[[1L]]$id, paste(ij_ids, collapse = ", "))
      schema_ok <- FALSE
    } else if (ij_missing > 0L) {
      lb_log(paste0("WARNING: %d assembled rep(s) have no IJ sidecar. Their ",
                    "per-fold rows are complete and their IJ cell total is ",
                    "not; re-run those reps with --ij-mcse."), ij_missing)
    }
  }
  ## The same rule for the per-draw IJ sidecar of `ij_draws = TRUE`.
  ijd <- .lb_ijdraws_report(ijd_total, length(rep_ids) * n_ijd_cells,
                            n_ijd_cells, args$test, ijd_ids)
  for (ln in ijd$lines) lb_log("%s", ln)
  if (ijd$violation) schema_ok <- FALSE

  ## Exit status: 0 complete, 1 broken, 2 partial. The rule and its
  ## reasons are at `sweep_exit_status()` (R/sweep_cli.R); the tests
  ## call that function.
  ## A dispatch that raised is a failure, whatever files are on disk:
  ## the sweep did not run to the end of its own plan.
  if (!is.null(dispatch_error)) {
    lb_log("DISPATCH ERROR (sweep marked broken): %s", dispatch_error)
    n_fail <- n_fail + 1L
  }
  status <- sweep_exit_status(n_fail, n_done_total, n_missing, args$test,
                              schema_ok)
  if (identical(status, 2L))
    lb_log("INCOMPLETE: %d rep(s) missing; re-run the same command to resume",
           n_missing)
  lb_log("%s %s (tasks done = %d, failures = %d, schema = %s)",
         if (status == 0L) "SWEEP OK" else if (status == 2L) "SWEEP PARTIAL"
         else "SWEEP FAIL",
         paste(args$models, collapse = ","), n_done_tasks, n_fail,
         if (schema_ok) "OK" else "VIOLATION")
  .lb_sweep_result(args, plan, dirs, rep_ids, status = status,
                   rep_counts = rep_counts, n_failed = n_fail,
                   n_done_tasks = n_done_tasks, schema_ok = schema_ok)
}

## The result of one sweep. `status` is the exit status of the script
## (0 complete, 1 failed, 2 partial; `sweep_exit_status()`).
#' @noRd
.lb_sweep_result <- function(args, plan, dirs, rep_ids, status,
                             rep_counts = NULL, n_failed = NA_integer_,
                             n_done_tasks = NA_integer_, schema_ok = NA,
                             dry_run = FALSE) {
  ids <- names(dirs)
  done <- vapply(ids, function(id) as.integer(rep_counts[[id]] %||% NA_integer_),
                 integer(1))
  structure(list(
    status = if (isTRUE(dry_run)) "dry run"
             else c("complete", "failed", "partial")[as.integer(status) + 1L],
    exit_status = as.integer(status),
    cells = data.frame(cell = ids, reps_done = unname(done),
                       requested = length(rep_ids), dir = unname(unlist(dirs)),
                       stringsAsFactors = FALSE),
    n_failed = as.integer(n_failed), n_done_tasks = as.integer(n_done_tasks),
    schema_ok = schema_ok, plan = plan, args = args),
    class = "lb_sweep_result")
}
