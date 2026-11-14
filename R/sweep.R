## sweep.R --- the R interface of a sweep: plan_sweep() and run_sweep().
##
## Both build the argument list that `parse_sweep_args()` builds for the
## script (`.lb_sweep_args()`), so the R call and `exec/run_sweep.R` run
## the same planner (`.lb_plan_sweep_args()`) and the same body
## (`.lb_run_sweep_args()`). The cells and the user methods are explicit
## arguments: they are registered for the call only and sent to the
## daemons in the task runtime (`R/registry_user.R`,
## `R/registry_user_methods.R`).

## The package source directory that the daemons load: the option
## `loobench.root`, else the directory of the loaded namespace. Under
## `devtools::load_all()` that is the package root; `system.file()`
## would give its `inst/` directory instead.
#' @noRd
.lb_pkg_dir <- function() {
  d <- getOption("loobench.root") %||% getNamespaceInfo("loobench", "path")
  normalizePath(d, mustWork = FALSE)
}

## The `methods` argument of `plan_sweep()` and `run_sweep()`,
## registered for the call. An empty argument stops with a message that
## names the two keywords, as `.lb_sweep_args()` does for an empty
## string.
#' @noRd
.lb_register_sweep_methods <- function(methods) {
  if (!length(methods))
    stop("methods: give method ids, or \"headline\" or \"reference\"",
         call. = FALSE)
  .lb_register_methods_arg(methods)
}

## The argument list of `parse_sweep_args()`, from R arguments. `given`
## says which of `reps`, `chains`, `iter_warmup`, `iter_sampling` the
## caller set: an unset sampler argument keeps the cell's own value.
##
## `methods` is a character vector of ids and keywords here. The caller
## splits its own `methods` argument with `.lb_register_sweep_methods()`
## and passes the user entries as `user_methods`. The ids must be
## registered before this function parses `config`.
#' @noRd
.lb_sweep_args <- function(cells, methods, reps, chains, iter_warmup,
                           iter_sampling, adapt_delta, max_treedepth,
                           sig_figs, extra, smoke, reps_from, tag, root, site,
                           workers, batch_size, time, mem, cpus, job_name,
                           ij_mcse, config, allow_reduced_reps,
                           keep_ckpts = FALSE, keep_draws = FALSE,
                           cmdstan = NULL,
                           controls_file = NULL, dry_run = FALSE,
                           user_methods = list(),
                           given = list(), call_text = "") {
  ca <- .lb_cells_arg(cells, "cells")
  methods <- as.character(methods)
  if (!length(methods) || any(is.na(methods) | !nzchar(methods)))
    stop("methods: give method ids, or \"headline\" or \"reference\"", call. = FALSE)
  smoke <- isTRUE(smoke)
  chains <- as.integer(chains)
  if (length(chains) != 1L || is.na(chains) || chains < 1L)
    stop("chains must be one positive integer", call. = FALSE)
  iter_sampling <- if (smoke && !isTRUE(given$iter_sampling))
                     as.integer(LB_TEST_S %/% chains)
                   else as.integer(iter_sampling)
  if (length(iter_sampling) != 1L || is.na(iter_sampling) || iter_sampling < 1L)
    stop("iter_sampling must be one positive integer", call. = FALSE)
  ## A reference sweep uses each cell's reference S, unless the caller
  ## gives iter_sampling.
  reference_mode <- "reference" %in% methods && !smoke && !isTRUE(given$iter_sampling)
  reps <- if (smoke && !isTRUE(given$reps)) LB_TEST_REPS else as.integer(reps)
  if (length(reps) != 1L || is.na(reps) || reps < 1L)
    stop("reps must be one integer >= 1", call. = FALSE)
  reps_from <- as.integer(reps_from)
  if (length(reps_from) != 1L || is.na(reps_from) || reps_from < 1L)
    stop("reps_from must be one integer >= 1", call. = FALSE)
  warn <- character(0)
  if (reps < 100L && !smoke) {
    if (!isTRUE(allow_reduced_reps))
      stop(sprintf(paste0("reps = %d is below the standard 100. A reduced-rep sweep ",
                          "leaves the results of its cells incomplete; set ",
                          "allow_reduced_reps = TRUE to run it, or use smoke = TRUE ",
                          "for a smoke test."), reps), call. = FALSE)
    warn <- c(warn, sprintf(paste0("reps = %d is below the standard 100, permitted by ",
                                   "allow_reduced_reps. The results of this (cell, ",
                                   "method) cell stay incomplete."), reps))
  }
  ## A site name, or a site entry (`R/site.R`); `site_def` is the entry
  ## or NULL.
  site_arg <- .lb_site_arg(site, "site")
  patch <- .lb_sampler_patch(
    chains = if (isTRUE(given$chains)) chains,
    iter_warmup = if (isTRUE(given$iter_warmup)) iter_warmup,
    adapt_delta = adapt_delta, max_treedepth = max_treedepth,
    sig_figs = sig_figs, extra = extra)
  ## S is passed apart from the patch. A patch with other chains makes the
  ## daemon use `S / chains` sampling iterations.
  if (!is.null(patch$chains) || isTRUE(given$iter_sampling) || smoke) patch$chains <- chains
  ## `lb_parse_config()` checks the values of a string; a list given by
  ## the caller takes the same check (`lb_check_config()`).
  config <- if (is.null(config) || is.character(config)) lb_parse_config(config)
            else lb_check_config(config, "run_sweep(config=)")
  user_cells <- ca$entries
  src <- if (is.list(cells)) attr(cells, "file") else NULL
  if (length(user_cells) && !is.null(src)) attr(user_cells, "file") <- src
  user_methods <- user_methods %||% list()
  ## The attribute of the list, else the attribute of the entries.
  methods_src <- .lb_methods_list_file(user_methods)
  int_or_na <- function(x) if (is.null(x)) NA_integer_ else as.integer(x)
  chr_or_na <- function(x) if (is.null(x)) NA_character_ else as.character(x)
  list(models = ca$ids, methods = methods, reference_mode = reference_mode,
       S = chains * iter_sampling, reps = reps, reps_from = reps_from,
       tag = as.character(tag), root = as.character(root),
       workers = int_or_na(workers), batch_size = int_or_na(batch_size),
       time = chr_or_na(time), mem = chr_or_na(mem), cpus = int_or_na(cpus),
       job_name = chr_or_na(job_name), site = site_arg$name,
       site_def = site_arg$def,
       site_source = if (isTRUE(given$site)) "argument" else if (smoke) "test" else "default",
       controls_file = chr_or_na(controls_file), cmdstan = chr_or_na(cmdstan),
       cells_file = chr_or_na(src), user_cells = user_cells,
       methods_file = chr_or_na(methods_src), user_methods = user_methods,
       manifest_row = NA_integer_, reps_source = if (smoke) "test" else "argument",
       ij_mcse = isTRUE(ij_mcse), sig_figs = NA_integer_, config = config,
       allow_reduced_reps = isTRUE(allow_reduced_reps),
       keep_ckpts = isTRUE(keep_ckpts), keep_draws = isTRUE(keep_draws),
       test = smoke, dry_run = isTRUE(dry_run),
       help = FALSE, warnings = warn, argv = call_text, sampler_patch = patch)
}

#' Plan a sweep
#'
#' What [run_sweep()] would run with the same arguments: the cells, their
#' fold counts, the methods each cell runs, the draw count `S`, the
#' tasks, the batch size, the workers and the SLURM sizing. It writes
#' nothing and fits nothing.
#'
#' @param cells Built-in cell ids, [model_entry()] objects, or a list of
#'   them (for example the result of [read_cells()]).
#' @param methods Method ids, the keywords `"headline"` (every method
#'   the cell supports) and `"reference"` (the cell's reference method),
#'   [method_entry()] objects, or a list of them (for example the result
#'   of [read_methods()]). A user method runs on the cells of the sweep
#'   with the built-in methods, and the sweep sends its entry to the
#'   daemons.
#' @param reps Reps per cell. Fewer than 100 needs
#'   `allow_reduced_reps = TRUE`.
#' @param chains,iter_warmup,iter_sampling,adapt_delta,max_treedepth,sig_figs
#'   Arguments of cmdstanr `$sample()`. The draw count is
#'   `S = chains * iter_sampling`; it names the sweep directory
#'   (`<root>/<cell>/S<S>[_<tag>]`). `chains`, `iter_warmup` and
#'   `iter_sampling` default to 4, 1000 and 1000; an argument that is not
#'   given keeps the cell's own value. `adapt_delta`, `max_treedepth`
#'   and `sig_figs` default to the cell's value. With
#'   `methods = "reference"` and no `iter_sampling`, each cell uses its
#'   reference draw count (16000).
#' @param ... Other arguments of `$sample()`, passed to every fit (for
#'   example `metric = "dense_e"`). The arguments that loobench sets
#'   itself are refused, and so is `thin`.
#' @param smoke A smoke test: `S = 400`, one rep, only the first fold
#'   batch of each rep.
#' @param reps_from First rep index.
#' @param tag Suffix of the sweep directory; use one tag per method set
#'   and sampler.
#' @param root Results root.
#' @param site `"local"` (daemons on this machine), `"cluster"` or
#'   another built-in SLURM site, or a SLURM site of your own:
#'   a [site_entry()] or [read_site()] result. When `site` is not given
#'   and the machine looks
#'   like a cluster login node (`sbatch` on the PATH, not inside a SLURM
#'   job), [run_sweep()] stops before it writes anything; give
#'   `site = "local"` to run there on purpose.
#' @param workers,batch_size,time,mem,cpus,job_name Pool size and SLURM
#'   sizing; `NULL` takes the planned value.
#' @param ij_mcse Run `cvbridge` with the IJ cell-total MCSE.
#' @param config Method configuration patches: `"method.key=value"`
#'   strings or a list.
#' @param allow_reduced_reps Permit `reps < 100`.
#' @return An object of class `lb_sweep_plan` (`plan`, `args`). It prints
#'   the plan; [as.data.frame()] gives one row per cell.
#' @seealso [run_sweep()]
#' @export
#' @examples
#' pl <- plan_sweep("sleep", methods = "psis", reps = 2, allow_reduced_reps = TRUE)
#' as.data.frame(pl)
plan_sweep <- function(cells, methods = "headline", reps = 100L,
                       chains = 4L, iter_warmup = 1000L, iter_sampling = 1000L,
                       adapt_delta = NULL, max_treedepth = NULL, sig_figs = NULL,
                       ..., smoke = FALSE, reps_from = 1L, tag = "",
                       root = lb_config()$refs_root, site = "local",
                       workers = NULL, batch_size = NULL, time = NULL,
                       mem = NULL, cpus = NULL, job_name = NULL,
                       ij_mcse = FALSE, config = NULL,
                       allow_reduced_reps = FALSE) {
  given <- list(reps = !missing(reps), chains = !missing(chains),
                iter_warmup = !missing(iter_warmup),
                iter_sampling = !missing(iter_sampling), site = !missing(site))
  ## The user methods are registered first: `.lb_sweep_args()` parses
  ## `config` against the method set of this call, and
  ## `.lb_plan_sweep_args()` resolves the ids.
  ma <- .lb_register_sweep_methods(methods)
  on.exit(.lb_pop_methods(ma$old), add = TRUE)
  args <- .lb_sweep_args(cells, ma$ids, reps, chains, iter_warmup, iter_sampling,
                         adapt_delta, max_treedepth, sig_figs, list(...), smoke,
                         reps_from, tag, root, site, workers, batch_size, time,
                         mem, cpus, job_name, ij_mcse, config, allow_reduced_reps,
                         user_methods = ma$entries, given = given,
                         call_text = paste(deparse(match.call()), collapse = " "))
  old <- .lb_push_cells(args$user_cells)
  on.exit(.lb_pop_cells(old), add = TRUE)
  structure(list(plan = .lb_plan_sweep_args(args), args = args),
            class = "lb_sweep_plan")
}

#' Run a sweep
#'
#' Fits every requested rep of every cell with every method, in folds,
#' on daemons on this machine (`site = "local"`) or as SLURM jobs, and
#' writes one per-rep file per rep under
#' `<root>/<cell>/S<S>[_<tag>]`. The call blocks until the dispatch ends.
#' Reps already on disk are not computed again, so the same call resumes
#' a sweep. A launch into a directory that holds output made with other
#' sampler settings, or that would mix two column sets, stops before it
#' writes anything.
#'
#' Run a long sweep in a separate process (for example
#' `Rscript -e 'loobench::run_sweep(...)'` under tmux or sbatch). Run a
#' smoke test (`smoke = TRUE`) interactively in R.
#'
#' @inheritParams plan_sweep
#' @param keep_ckpts Keep the fold checkpoints after a rep is assembled.
#' @param keep_draws Keep the per-draw held-out log-likelihood of every
#'   fold (full fit, and fold refit where `brute` runs) in one draws
#'   sidecar per rep ([draws_sidecar_path()]).
#' @param cmdstan Path of a CmdStan installation.
#' @param controls_file Path of the live controls file of a SLURM sweep.
#' @param dry_run Plan, write the sweep manifest into a temporary root,
#'   and dispatch nothing.
#' @return An object of class `lb_sweep_result`: `status` (`"complete"`,
#'   `"partial"`, `"failed"` or `"dry run"`), `exit_status` (0, 2, 1),
#'   `cells` (a data frame: cell, reps done, reps requested, directory),
#'   the task counts, the plan and the arguments.
#' @seealso [plan_sweep()]
#' @export
run_sweep <- function(cells, methods = "headline", reps = 100L,
                      chains = 4L, iter_warmup = 1000L, iter_sampling = 1000L,
                      adapt_delta = NULL, max_treedepth = NULL, sig_figs = NULL,
                      ..., smoke = FALSE, reps_from = 1L, tag = "",
                      root = lb_config()$refs_root, site = "local",
                      workers = NULL, batch_size = NULL, time = NULL,
                      mem = NULL, cpus = NULL, job_name = NULL,
                      ij_mcse = FALSE, config = NULL,
                      allow_reduced_reps = FALSE, keep_ckpts = FALSE,
                      keep_draws = FALSE,
                      cmdstan = NULL, controls_file = NULL, dry_run = FALSE) {
  given <- list(reps = !missing(reps), chains = !missing(chains),
                iter_warmup = !missing(iter_warmup),
                iter_sampling = !missing(iter_sampling), site = !missing(site))
  ## As in `plan_sweep()`: the user methods are registered before any id
  ## is resolved, and the registration ends with this call.
  ma <- .lb_register_sweep_methods(methods)
  on.exit(.lb_pop_methods(ma$old), add = TRUE)
  args <- .lb_sweep_args(cells, ma$ids, reps, chains, iter_warmup, iter_sampling,
                         adapt_delta, max_treedepth, sig_figs, list(...), smoke,
                         reps_from, tag, root, site, workers, batch_size, time,
                         mem, cpus, job_name, ij_mcse, config, allow_reduced_reps,
                         keep_ckpts = keep_ckpts, keep_draws = keep_draws,
                         cmdstan = cmdstan,
                         controls_file = controls_file, dry_run = dry_run,
                         user_methods = ma$entries, given = given,
                         call_text = paste(deparse(match.call()), collapse = " "))
  old <- .lb_push_cells(args$user_cells)
  on.exit(.lb_pop_cells(old), add = TRUE)
  .lb_run_sweep_args(args, pkg_dir = .lb_pkg_dir())
}

# ── Methods of the result objects ─────────────────────────────────────

#' @export
as.data.frame.lb_sweep_plan <- function(x, ...) {
  cl <- x$plan$cells
  data.frame(cell = vapply(cl, function(c) c$id, character(1)),
             S = vapply(cl, function(c) as.integer(c$S), integer(1)),
             folds = vapply(cl, function(c) as.integer(c$n_folds), integer(1)),
             batch = vapply(cl, function(c) as.integer(c$batch_size), integer(1)),
             tasks = vapply(cl, function(c) as.integer(c$tasks), integer(1)),
             cost = vapply(cl, function(c) c$cost, character(1)),
             methods = vapply(cl, function(c) paste(c$methods, collapse = ","),
                              character(1)),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' @export
summary.lb_sweep_plan <- function(object, ...) as.data.frame(object)

#' @export
print.lb_sweep_plan <- function(x, ...) {
  for (ln in lb_sweep_banner_lines(x$args, x$plan)) cat(sprintf("%s\n", ln))
  d <- as.data.frame(x)
  cat(sprintf("%-22s %6s %6s %6s %6s %6s  %s\n", "cell", "S", "folds", "batch",
              "tasks", "cost", "methods"))
  for (i in seq_len(nrow(d)))
    cat(sprintf("%-22s %6d %6s %6d %6d %6s  %s\n", d$cell[i], d$S[i],
                if (is.na(d$folds[i])) "?" else format(d$folds[i]), d$batch[i],
                d$tasks[i], d$cost[i], d$methods[i]))
  for (w in c(x$args$warnings, x$plan$warnings)) cat(sprintf("WARNING: %s\n", w))
  invisible(x)
}

#' @export
as.data.frame.lb_sweep_result <- function(x, ...) x$cells

#' @export
summary.lb_sweep_result <- function(object, ...) object$cells

#' @export
print.lb_sweep_result <- function(x, ...) {
  cat(sprintf("sweep: %s (tasks done %s, failed %s)\n", x$status,
              format(x$n_done_tasks), format(x$n_failed)))
  for (i in seq_len(nrow(x$cells)))
    cat(sprintf("  %-22s %4s / %-4d %s\n", x$cells$cell[i],
                if (is.na(x$cells$reps_done[i])) "-" else format(x$cells$reps_done[i]),
                as.integer(x$cells$requested[i]), x$cells$dir[i]))
  invisible(x)
}
