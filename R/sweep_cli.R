## sweep_cli.R --- the sweep command line: flags, parsing and planning.
##
## `exec/run_sweep.R` reads its flags with `parse_sweep_args()`, plans the
## sweep with `.lb_plan_sweep_args()` and runs it. These functions are
## package code, so that the R interface and the script share one
## implementation. Tests: `tests/testthat/test-run-sweep-args.R`.

## ── Flag table ────────────────────────────────────────────────────────

LB_SWEEP_VALUE_FLAGS <- c("--models", "--methods", "--S", "--reps",
                          "--reps-from", "--tag", "--root", "--workers",
                          "--batch-size", "--time", "--mem", "--cpus",
                          "--job-name", "--site", "--controls-file",
                          "--cmdstan", "--manifest-row", "--sig-figs",
                          "--config", "--cells-file", "--methods-file",
                          "--site-file")
LB_SWEEP_SWITCHES    <- c("--test", "--dry-run", "--ij-mcse",
                          "--allow-reduced-reps", "--keep-ckpts",
                          "--keep-draws", "--help")
## `.lb_sweep_sites()` (the site names without a site file) is in R/site.R.

## Default worker cap of one master (see `--workers` above).
LB_WORKER_CAP <- 150L
## `--test` constants.
LB_TEST_REPS <- 1L
LB_TEST_S    <- 400L


LB_SWEEP_USAGE <- paste(
  "usage: Rscript exec/run_sweep.R --models <ids|all> --methods <ids|headline|reference>",
  "         --S 4000 --reps 100 [--reps-from 1] [--tag <suffix>] [--root refs_loobench]",
  "         [--workers N --batch-size B --time HH:MM:SS --mem 8G --cpus 4 --job-name J]",
  "         [--site <name>|local | --site-file site.R] [--controls-file F]",
  "         [--cmdstan PATH]",
  "         [--test] [--dry-run] [--manifest-row K]",
  "         [--allow-reduced-reps] [--keep-ckpts] [--keep-draws] [--ij-mcse] [--sig-figs N]",
  "         [--config <method>.<key>=<value>[,...]] [--cells-file cells.R]",
  "         [--methods-file methods.R]",
  "--cells-file F registers the model_entry() cells of the R file F first.",
  "--methods-file F registers the method_entry() methods of the R file F first;",
  "  --methods must name the id of each one that the sweep runs.",
  "--site-file F runs SLURM daemons with the site_entry() of the R file F.",
  "--manifest-row K fills --models, --methods, --S, --reps, --tag, --ij-mcse",
  "  and --sig-figs from row K of inst/manifest/sweeps.csv; an explicit flag takes precedence.",
  "exit status: 0 complete, 1 failed, 2 partial (reps missing, resume)",
  sep = "\n")

## ── Argument parsing ──────────────────────────────────────────────────

## `--flag=value` and `--flag value` are the same thing. Normalizing here
## keeps every later lookup a plain `match()`.
.lb_normalise_argv <- function(argv) {
  argv <- as.character(argv)
  out <- character(0)
  for (a in argv) {
    if (grepl("^--[A-Za-z0-9-]+=", a)) {
      out <- c(out, sub("=.*$", "", a), sub("^[^=]*=", "", a))
    } else {
      out <- c(out, a)
    }
  }
  out
}

## The value of one flag. No value of a flag of this package starts with
## `--`, so a word that does means that the value is missing: `--time
## --test` took the switch as the walltime and turned it on as well.
##
## `who` names the script in the message. `exec/run_queue.R` reads its
## own flags with this function.
.lb_flag_value <- function(argv, flag, who = "run_sweep.R") {
  i <- match(flag, argv)
  if (is.na(i)) return(NULL)
  if (i == length(argv))
    stop(sprintf("%s: %s needs a value", who, flag))
  v <- argv[[i + 1L]]
  if (grepl("^--", v))
    stop(sprintf("%s: %s needs a value, got the flag %s", who, flag, v))
  v
}

## Refuse a flag that the command line holds twice. The first value won,
## so `--methods psis --methods mixis` ran `psis` alone.
.lb_check_repeated_flags <- function(argv, who = "run_sweep.R") {
  flags <- grep("^--", as.character(argv), value = TRUE)
  dup <- unique(flags[duplicated(flags)])
  if (!length(dup)) return(invisible(argv))
  hint <- if ("--config" %in% dup)
            paste0("\ngive --config once, as one comma list: ",
                   "--config m.key1=1,m.key2=2")
          else ""
  stop(sprintf("%s: flag(s) given more than once: %s%s", who,
               paste(dup, collapse = ", "), hint))
}

## Method and cell lists arrive as `a,b` from a shell and as `a+b` from
## `sbatch --export` (which splits its own value on commas; see the
## Makefile's `+` convention) and as `a;b` from sweeps.csv. A repeated
## id is kept once, in the order of the first use: `--models sleep,sleep`
## is one cell.
.lb_split_ids <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  out <- strsplit(x, "[,+[:space:];]+")[[1L]]
  unique(out[nzchar(out)])
}

## A whole-number flag value. Digits only, so `--reps 1.5` and
## `--reps -5` stop here instead of becoming 1 and -5. `min` is the
## lowest value the flag takes; `NA` means no lower bound.
.lb_int <- function(x, flag, who = "run_sweep.R", min = NA_integer_) {
  s <- trimws(paste(as.character(x), collapse = " "))
  if (!grepl("^[0-9]+$", s))
    stop(sprintf("%s: %s must be an integer of digits only, got '%s'", who,
                 flag, s))
  v <- suppressWarnings(as.integer(s))
  if (is.na(v))
    stop(sprintf("%s: %s is above the largest integer, got '%s'", who, flag, s))
  if (!is.na(min) && v < min)
    stop(sprintf("%s: %s must be at least %d, got %d", who, flag,
                 as.integer(min), v))
  v
}

## `--cells-file F` of the scripts: read the cells of F (`read_cells()`)
## and register them for the rest of the process before
## `parse_sweep_args()` runs. The parser checks every `--models` id and
## expands `--models all`, so it must already know the user cells. This
## function evaluates the file; the parser does not. Returns the entries (an
## empty list without the flag); the caller puts them in
## `args$user_cells`, which sends them to the daemons.
lb_register_cells_arg <- function(argv) {
  f <- .lb_flag_value(.lb_normalise_argv(argv), "--cells-file")
  if (is.null(f)) return(list())
  cells <- read_cells(f)
  .lb_push_cells(cells)
  lb_log("cells file %s: %d cell(s): %s", attr(cells, "file"), length(cells),
         paste(names(cells), collapse = ", "))
  cells
}

## `--methods-file F` of the scripts: read the methods of F
## (`read_methods()`) and register them for the rest of the process
## before `parse_sweep_args()` runs. The parser resolves the ids of
## `--methods` and parses `--config <method>.<key>=<value>` against the
## method set of this process, so it must already know the user
## methods. This function evaluates the file; the parser does not.
##
## `--methods-file` only registers the methods. A user method runs when
## `--methods` names its id, as a built-in method does.
##
## Returns the entries (an empty list without the flag); the caller puts
## them in `args$user_methods` with `lb_methods_file_arg()`.
lb_register_methods_arg <- function(argv) {
  f <- .lb_flag_value(.lb_normalise_argv(argv), "--methods-file")
  if (is.null(f)) return(list())
  methods <- read_methods(f)
  .lb_push_methods(methods)
  lb_log("methods file %s: %d method(s): %s", attr(methods, "file"),
         length(methods), paste(names(methods), collapse = ", "))
  methods
}

## The user methods of a script's argument list: the entries that
## `lb_register_methods_arg()` reads, and the absolute path of their
## methods file. `run_sweep()` sets the same two fields
## (`.lb_sweep_args()`), so the script and the R call write the same
## sweep manifest, send the same task runtime to the daemons and run the
## same resume check. Without a methods file, `args` keeps its values.
lb_methods_file_arg <- function(args, user_methods = list()) {
  args$user_methods <- user_methods %||% list()
  f <- attr(args$user_methods, "file")
  if (!is.null(f)) args$methods_file <- as.character(f)
  args
}

## The site file of a parsed argument list (`--site-file`,
## `LOOBENCH_SITE_FILE`): read it with `read_site()` and set `site` (its
## name) and `site_def` (the entry). The parser records only the path,
## so that it stays pure. Unchanged when there is no site file or the
## entry is already set (the R interface sets `site_def` itself).
lb_site_file_arg <- function(args) {
  f <- args$site_file
  if (!is.null(args$site_def) || is.null(f) || length(f) != 1L || is.na(f)) return(args)
  s <- read_site(f)
  lb_log("site file %s: site %s", attr(s, "file"), s$name)
  args$site <- s$name
  args$site_def <- s
  args
}

## Parse the sweep command line
##
## Pure: it touches no output tree, sets no environment variable and
## evaluates no file. The only file it reads is
## `inst/manifest/sweeps.csv`, and only when `--manifest-row` is given.
## The row then fills `models`, `methods`, `S`, `reps`, `tag`, the IJ
## switch (`ij_mcse`) and the precision (`sig_figs`); a flag on the
## command line takes precedence over the row. User cells
## (`--cells-file`) and user methods (`--methods-file`) must be
## registered before the call (`lb_register_cells_arg()`,
## `lb_register_methods_arg()`); the
## parser only records the paths. `user_cells` and `user_methods` are
## empty lists here; the caller sets them (`lb_methods_file_arg()` for
## the methods). A site file (`--site-file`, `LOOBENCH_SITE_FILE`) is
## also only recorded: `site_file` is its path and `site` is `NA` until
## `lb_site_file_arg()` reads it (`.lb_run_sweep_args()` does).
##
## The site, in order: `--site` or `--site-file` (both is an error);
## `--test` gives `local`; `LOOBENCH_SITE_FILE` or `LOOBENCH_SITE` (both
## set is an error); else `local`.
##
## @param argv character vector, normally `commandArgs(trailingOnly = TRUE)`.
## @param manifest_path path of `sweeps.csv`; `NULL` resolves it through
##   `lb_path("manifest", "sweeps.csv")`.
## @param root_default results root when `--root` is absent.
## @param site_default site when neither `--site` nor `--test` is given:
##   `lb_config()$site`, that is `LOOBENCH_SITE`, else `local`. A new
##   user runs on one machine first. The cluster launchers of this
##   package (`exec/run_sweep_launch.sh`, `exec/run_queue.R`) always pass
##   `--site` or `--site-file`, so a master on a login node never runs
##   local daemons by default.
## @param site_file_default site file when no site flag and no `--test`
##   is given: `lb_config()$site_file`, that is `LOOBENCH_SITE_FILE`.
## @return A named list of resolved arguments, plus `$warnings` (the
##   policy warnings the caller must print) and `$argv` (the normalized
##   input).
parse_sweep_args <- function(argv,
                             manifest_path = NULL,
                             root_default = "refs_loobench",
                             site_default = lb_config()$site,
                             site_file_default = lb_config()$site_file) {
  argv <- .lb_normalise_argv(argv)
  flags <- grep("^--", argv, value = TRUE)
  unknown <- setdiff(flags, c(LB_SWEEP_VALUE_FLAGS, LB_SWEEP_SWITCHES))
  if (length(unknown))
    stop(sprintf("run_sweep.R: unknown flag(s): %s\nknown flags: %s\n%s",
                 paste(unknown, collapse = ", "),
                 paste(c(LB_SWEEP_VALUE_FLAGS, LB_SWEEP_SWITCHES),
                       collapse = " "),
                 LB_SWEEP_USAGE))
  .lb_check_repeated_flags(argv, "run_sweep.R")
  ## A word that is neither a flag nor the value of a value flag is an
  ## error. If it were ignored, `--methods a b` would run `a` only.
  is_value <- c(FALSE, utils::head(argv, -1L) %in% LB_SWEEP_VALUE_FLAGS)
  stray <- argv[!grepl("^--", argv) & !is_value]
  if (length(stray))
    stop(sprintf(paste0("run_sweep.R: unexpected word(s): %s\n",
                        "a list value is ONE word: --methods a,b (or a+b)\n%s"),
                 paste(stray, collapse = ", "), LB_SWEEP_USAGE))

  given <- function(f) f %in% argv
  val   <- function(f) .lb_flag_value(argv, f)
  warn  <- character(0)

  help    <- given("--help")
  test    <- given("--test")
  dry_run <- given("--dry-run")

  ## ── manifest row (fills only what the caller did not give) ────────
  row <- NULL
  row_k <- NA_integer_
  if (given("--manifest-row")) {
    row_k <- .lb_int(val("--manifest-row"), "--manifest-row")
    path <- manifest_path %||% lb_path("manifest", "sweeps.csv")
    if (!file.exists(path))
      stop(sprintf("run_sweep.R: sweeps.csv not found at %s", path))
    csv <- utils::read.csv(path, stringsAsFactors = FALSE)
    if (row_k < 1L || row_k > nrow(csv))
      stop(sprintf("run_sweep.R: --manifest-row %d outside 1:%d (%s)",
                   row_k, nrow(csv), path))
    row <- csv[row_k, , drop = FALSE]
  }

  ## ── selection ─────────────────────────────────────────────────────
  models_s <- if (given("--models")) val("--models")
              else if (!is.null(row)) row$cell else NA_character_
  if (is.na(models_s) || !nzchar(models_s))
    stop(sprintf("run_sweep.R: --models is required\n%s", LB_SWEEP_USAGE))
  models <- if (identical(trimws(models_s), "all")) registry_ids()
            else .lb_split_ids(models_s)
  for (m in models) resolve_model(m)   # unknown id fails with the id list

  methods_s <- if (given("--methods")) val("--methods")
               else if (!is.null(row)) row$methods else NA_character_
  if (is.na(methods_s) || !nzchar(methods_s))
    stop(sprintf("run_sweep.R: --methods is required\n%s", LB_SWEEP_USAGE))
  methods <- .lb_split_ids(methods_s)
  reference_mode <- "reference" %in% methods

  ## ── S: explicit > --test > reference policy > manifest row > 4000 ──
  S <- if (given("--S")) .lb_int(val("--S"), "--S")
       else if (test) LB_TEST_S
       else if (reference_mode) 16000L
       else if (!is.null(row)) as.integer(row$S)
       else 4000L
  if (reference_mode && !test && S != 16000L)
    warn <- c(warn, sprintf(paste0("--methods reference ignores --S %d: every cell's ",
                                   "reference S is its registry reference$S (16000, ",
                                   "the canonical reference S)"), S))
  if (S < 1L) stop("run_sweep.R: --S must be positive")

  ## ── reps: explicit > --test > row > 100 ───────────────────────────
  ## The reduced-rep check below depends on the source of the count as
  ## well as on its value, so `reps_source` is kept.
  allow_reduced <- given("--allow-reduced-reps")
  reps_source <- if (given("--reps")) "flag"
                 else if (test) "test"
                 else if (!is.null(row)) "row"
                 else "default"
  reps <- switch(reps_source,
                 flag  = .lb_int(val("--reps"), "--reps"),
                 test  = LB_TEST_REPS,
                 row   = as.integer(row$reps),
                 100L)
  if (is.na(reps) || reps < 1L) stop("run_sweep.R: --reps must be >= 1")
  reps_from <- if (given("--reps-from")) .lb_int(val("--reps-from"), "--reps-from") else 1L
  if (reps_from < 1L) stop("run_sweep.R: --reps-from must be >= 1")
  ## A sweep with fewer than 100 reps needs the user's explicit
  ## permission. The CLI cannot ask, so it stops. The user reads a banner
  ## warning after the allocation is spent, and a 20-rep sweep can leave
  ## the results of a method incomplete. `--test` needs no flag: it uses
  ## one rep by definition. The `reps` of a manifest row needs no flag
  ## either: the checked-in row records the reduced count on purpose.
  from_row <- identical(reps_source, "row")
  if (reps < 100L && !identical(reps_source, "test") && !from_row && !allow_reduced)
    stop(sprintf(paste0("run_sweep.R: --reps %d is below the standard 100 ",
                        "(source: %s).\nA reduced-rep sweep needs explicit ",
                        "permission. Ask the user first; then re-run with ",
                        "--allow-reduced-reps.\nFor a smoke test use --test."),
                 reps, reps_source))
  if (reps < 100L && (allow_reduced || from_row) && !identical(reps_source, "test"))
    warn <- c(warn, sprintf(paste0("--reps %d is below the standard 100, ",
                                   "permitted by %s. The results of this ",
                                   "(cell, method) cell stay incomplete."), reps,
                            if (from_row) "the manifest row" else "--allow-reduced-reps"))

  ## ── IJ-MCSE: the switch, or the manifest row's own column ─────────
  ## `cvbridge$config$ij_mcse` is FALSE in the registry and TRUE on the
  ## 24 IJ rows of `sweeps.csv`. The column is the only manifest source;
  ## `notes` is prose for the reader and is not parsed.
  ij_mcse <- given("--ij-mcse")
  if (!is.null(row)) {
    if (!"ij_mcse" %in% names(row))
      warn <- c(warn, sprintf(paste0("%s has no ij_mcse column: row %d cannot ",
                                     "say whether it is an IJ-MCSE row. ",
                                     "Use the shipped inst/manifest/sweeps.csv, ",
                                     "or pass --ij-mcse explicitly."),
                              manifest_path %||% "sweeps.csv", row_k))
    else if (isTRUE(as.logical(row$ij_mcse[[1L]]))) ij_mcse <- TRUE
  }

  ## ── CSV precision ─────────────────────────────────────────────────
  ## Absent by default. Absent leaves the sampler list unchanged: the
  ## registry `sig_figs` of the cell (student_r2d2 needs 18) then reaches
  ## `fit_one_target()` through `sampling_for()`. The CmdStan range is 1
  ## to 18. The parser refuses a value outside it, so that `$sample()` on
  ## a daemon does not fail three hours later. Order: the flag, else the
  ## `sig_figs` column of the manifest row, else absent. A row run with
  ## the flag carries the column, because a resume with another value
  ## stops. A manifest without the column gives absent.
  row_sig <- if (!is.null(row) && "sig_figs" %in% names(row))
               suppressWarnings(as.integer(row$sig_figs[[1L]])) else NA_integer_
  sig_figs <- if (given("--sig-figs")) .lb_int(val("--sig-figs"), "--sig-figs")
              else row_sig
  if (!is.na(sig_figs) && (sig_figs < 1L || sig_figs > 18L))
    stop(sprintf(paste0("run_sweep.R: --sig-figs %d outside the CmdStan range ",
                        "1:18 (the CmdStan default is 8)"), sig_figs))

  if (given("--site") && given("--site-file"))
    stop("run_sweep.R: give --site or --site-file, not both")
  env_site_set <- nzchar(lb_config()$site_env)
  env_file <- if (is.null(site_file_default) || is.na(site_file_default)) ""
              else as.character(site_file_default)
  use_env <- !given("--site") && !given("--site-file") && !test
  if (use_env && nzchar(env_file) && env_site_set)
    stop(paste0("run_sweep.R: LOOBENCH_SITE and LOOBENCH_SITE_FILE are both set; ",
                "unset one, or give --site or --site-file"))
  site_file <- if (given("--site-file")) val("--site-file")
               else if (use_env && nzchar(env_file)) env_file else NA_character_
  ## The name of a site file is known only after `lb_site_file_arg()`.
  site <- if (!is.na(site_file)) NA_character_
          else if (given("--site")) val("--site") else if (test) "local" else site_default
  ## Where the site came from. `.lb_login_node_site_msg()` stops a local
  ## sweep on a login node unless the site was chosen on purpose
  ## (`--site`, `--site-file`, `LOOBENCH_SITE` or `LOOBENCH_SITE_FILE`).
  site_source <- if (given("--site") || given("--site-file")) "flag"
                 else if (test) "test"
                 else if (env_site_set || nzchar(env_file)) "env" else "default"
  if (is.na(site_file) && !site %in% .lb_sweep_sites())
    stop(sprintf("run_sweep.R: --site must be one of %s, got '%s'; for another SLURM cluster use --site-file",
                 paste(.lb_sweep_sites(), collapse = "|"), site))

  ## `min`: the pool size, the fold batch and the CPU count of a daemon
  ## are counts of one or more. A value below one stops with a message.
  opt_int <- function(f, min = NA_integer_)
    if (given(f)) .lb_int(val(f), f, min = min) else NA_integer_
  opt_chr <- function(f) if (given(f)) val(f) else NA_character_

  ## ── tag: explicit > manifest row > none ───────────────────────────
  ## The row's `tag` names its sweep directory (`<cell>/S<S>_<tag>`).
  ## Without it, two rows of one (cell, S) would share checkpoint paths.
  ## A sweeps.csv without a `tag` column gives no tag.
  tag <- if (given("--tag")) val("--tag")
         else if (!is.null(row) && "tag" %in% names(row) &&
                  !is.na(row$tag[[1L]])) as.character(row$tag[[1L]])
         else ""

  list(models = models, methods = methods, reference_mode = reference_mode,
       S = S, reps = reps, reps_from = reps_from,
       tag = tag,
       root = if (given("--root")) val("--root") else root_default,
       workers = opt_int("--workers", min = 1L),
       batch_size = opt_int("--batch-size", min = 1L),
       time = opt_chr("--time"), mem = opt_chr("--mem"),
       cpus = opt_int("--cpus", min = 1L), job_name = opt_chr("--job-name"),
       site = site, site_source = site_source, site_file = site_file,
       controls_file = opt_chr("--controls-file"),
       cmdstan = opt_chr("--cmdstan"),
       cells_file = opt_chr("--cells-file"), user_cells = list(),
       methods_file = opt_chr("--methods-file"), user_methods = list(),
       manifest_row = row_k, reps_source = reps_source,
       ij_mcse = isTRUE(ij_mcse), sig_figs = sig_figs,
       config = lb_parse_config(if (given("--config")) val("--config") else NULL),
       allow_reduced_reps = allow_reduced, keep_ckpts = given("--keep-ckpts"),
       keep_draws = given("--keep-draws"),
       test = test, dry_run = dry_run, help = help,
       warnings = warn, argv = argv)
}

## ── Planning (pure) ───────────────────────────────────────────────────

## The method whose config `--ij-mcse` patches. One method carries the
## covariance-aware IJ cell total (`R/est_bridge.R`), and the 24 IJ rows
## of the manifest all run it alone.
LB_IJ_METHOD <- "cvbridge"

## The runtime config patch of `--ij-mcse`
##
## `runtime$config` is named by method id and is merged into that
## method's registry `config` by `R/worker.R::.lb_task_entries()`, which
## both `run_task()` and `.lb_batch_size()` call. The flag alone is
## therefore sufficient: the method needs every fold of the rep in one
## task, the master builds one task per rep, and the worker refuses a
## partial fold set.
##
## An existing patch is kept: [utils::modifyList()] merges recursively,
## so a caller's `cvbridge$mcse_gate` stays and only `ij_mcse` is added.
##
## @param config existing `runtime$config`, or `NULL`.
## @param on is `--ij-mcse` in force?
## @return The merged config list, or `config` unchanged when `on` is
##   `FALSE`.
lb_ij_config <- function(config = NULL, on = TRUE) {
  if (!isTRUE(on)) return(config)
  patch <- list(list(ij_mcse = TRUE))
  names(patch) <- LB_IJ_METHOD
  utils::modifyList(config %||% list(), patch)
}

## Stop a launch with `ij_draws = TRUE` and without the IJ terms
##
## The per-draw IJ sidecar holds the vectors of the IJ terms, so a method
## with `ij_draws = TRUE` needs `ij_mcse = TRUE` (`--ij-mcse`, or
## `--config <id>.ij_mcse=TRUE`). Without it the sweep would run and
## write no sidecar.
##
## @param config `runtime$config` before the `--ij-mcse` patch.
## @param ij_mcse is `--ij-mcse` in force?
## @return `config`, invisibly.
lb_check_ij_draws <- function(config, ij_mcse) {
  cfg <- lb_ij_config(config, ij_mcse) %||% list()
  ## The registry config of the method, with the patch on top, as the
  ## worker merges it (`.lb_task_entries()`).
  bad <- names(cfg)[vapply(names(cfg), function(id) {
    x <- cfg[[id]]
    if (!is.list(x)) return(FALSE)
    x <- utils::modifyList(.lb_find_method(id)$config %||% list(), x)
    isTRUE(x$ij_draws) && !isTRUE(x$ij_mcse)
  }, logical(1))]
  if (length(bad))
    stop(sprintf(paste0("run_sweep: %s: ij_draws = TRUE needs ij_mcse = TRUE ",
                        "(--ij-mcse, or --config <id>.ij_mcse=TRUE)"),
                 paste(bad, collapse = ", ")), call. = FALSE)
  invisible(config)
}

## Parse `--config`: method settings for one sweep
##
## `"<method>.<key>=<value>[,<method>.<key>=<value>...]"` becomes the
## nested list that `runtime$config` takes (named by method id, merged
## into the registry `config` of that method). The method must be a
## registry id and the key must already exist in its registry `config`,
## so a misspelled key stops the sweep instead of being ignored. A value
## that parses as a number (including `Inf` and `-Inf`) is numeric,
## `TRUE` / `FALSE` are logical, anything else stays a string.
##
## Example: `brute_mm.bias_gate=-Inf,brute_mm.k_gate=-Inf`
## makes the moment-matching trigger fire on every fold with finite
## diagnostics, i.e.
## brute-force + MM on every fold.
##
## @param s the flag value, or `NA` / `NULL` when absent.
## @param registry the method registry (injected by the tests).
## @return A named list, or `NULL` when `s` is absent.
lb_parse_config <- function(s, registry = .lb_method_set()) {
  if (is.null(s) || length(s) != 1L || is.na(s) || !nzchar(s)) return(NULL)
  out <- list()
  for (pair in strsplit(s, ",", fixed = TRUE)[[1L]]) {
    m <- regmatches(pair, regexec("^([A-Za-z0-9_]+)\\.([A-Za-z0-9_]+)=(.+)$", pair))[[1L]]
    if (length(m) != 4L)
      stop(sprintf("run_sweep.R: --config entry '%s' is not <method>.<key>=<value>", pair))
    id <- m[2L]; key <- m[3L]; raw <- m[4L]
    if (!id %in% names(registry))
      stop(sprintf("run_sweep.R: --config: unknown method id '%s'", id))
    if (!key %in% names(registry[[id]]$config %||% list()))
      stop(sprintf("run_sweep.R: --config: method '%s' has no config key '%s' (keys: %s)",
                   id, key, paste(names(registry[[id]]$config), collapse = ", ")))
    num <- suppressWarnings(as.numeric(raw))
    val <- if (raw %in% c("TRUE", "FALSE")) as.logical(raw)
           else if (!is.na(num)) num else raw
    out[[id]] <- c(out[[id]] %||% list(), stats::setNames(list(val), key))
  }
  lb_check_config(out, "run_sweep.R: --config")
}

## Config keys whose value set is fixed, with the accepted values. The
## estimator of such a key runs in a `tryCatch()`, so a wrong value
## must stop the launch before any task runs.
.LB_CONFIG_ENUM <- list(tail_reff = LB_MM_TAIL_REFF)

## The retry counts that the proposal-seed layout bounds, and the
## methods that read them as such. `mlbridge_marg` takes one proposal
## seed per try (`.lb_es_proposal_seed()`, R/fit.R), and the layout has
## [LB_PROPOSAL_MAX_TRY] slots per stream. A count above that stops
## inside the task, after every fit of the fold. The other `marg`
## methods read the same keys as a marginal-fit retry count, which has
## no such bound.
.LB_CONFIG_TRY_KEYS    <- c("n_try_full", "n_try_fold")
.LB_CONFIG_TRY_METHODS <- "mlbridge_marg"

## Is `v` one whole number in `1:hi`?
.lb_whole_in <- function(v, hi) {
  n <- suppressWarnings(as.integer(v))
  length(v) == 1L && !is.na(n) && n >= 1L && n <= hi &&
    isTRUE(all.equal(as.numeric(n), suppressWarnings(as.numeric(v))))
}

## Check the values of a config patch and return it. The patch is a
## named list of named lists (`lb_parse_config()` output, or the
## `config` argument of `run_sweep()`). `who` names the source in the
## message.
lb_check_config <- function(config, who = "config") {
  for (id in names(config %||% list())) {
    keys <- config[[id]]
    for (key in names(keys %||% list())) {
      if (id %in% .LB_CONFIG_TRY_METHODS && key %in% .LB_CONFIG_TRY_KEYS &&
          !.lb_whole_in(keys[[key]], LB_PROPOSAL_MAX_TRY))
        stop(sprintf(paste0("%s: method '%s' key '%s' takes one whole number ",
                            "in 1:%d (the proposal seed layout has %d slots ",
                            "per stream), not %s"), who, id, key,
                     LB_PROPOSAL_MAX_TRY, LB_PROPOSAL_MAX_TRY,
                     paste(utils::head(format(keys[[key]]), 3L), collapse = ", ")),
             call. = FALSE)
      ok <- .LB_CONFIG_ENUM[[key]]
      if (is.null(ok)) next
      v <- keys[[key]]
      if (!is.character(v) || length(v) != 1L || is.na(v) || !(v %in% ok))
        stop(sprintf("%s: method '%s' key '%s' takes %s, not %s", who, id, key,
                     paste(sprintf("\"%s\"", ok), collapse = " or "),
                     if (is.null(v) || !length(v)) "NULL"
                     else paste(utils::head(format(v), 3L), collapse = ", ")),
             call. = FALSE)
    }
  }
  config
}

## One-line label of a `--config` list, for the banner and the log.
lb_config_label <- function(config) {
  if (!length(config)) return("-")
  paste(unlist(lapply(names(config), function(id)
    sprintf("%s.%s=%s", id, names(config[[id]]),
            vapply(config[[id]], format, character(1))))), collapse = ",")
}

## ── The login-node guard (pure) ───────────────────────────────────────
##
## A sweep without a site runs its daemons on this machine. Daemons must
## not run on a cluster login node, and the default site `local` makes
## this mistake easy. A local sweep therefore stops when the site was
## not chosen on purpose and the machine looks like a login node:
## `sbatch` is on the PATH and the process is not inside a SLURM job.
## `--site`, `site =` and `LOOBENCH_SITE` choose on purpose. The jobs
## that run local daemons (`sweep_job_script()` jobs) run inside a job
## and pass `--site local`.
##
## The job id comes from `slurm_job_id()` (R/cluster.R): that file is
## the one place that reads the SLURM environment.
##
## @param site the resolved site.
## @param source where it came from: "flag", "env", "argument" (chosen),
##   "test", "default" (not chosen); NULL for a hand-built argument list.
## @return NULL when the sweep may continue, else the message.
#' @noRd
.lb_login_node_site_msg <- function(site, source,
                                    in_job = nzchar(slurm_job_id()),
                                    has_sbatch = nzchar(Sys.which("sbatch"))) {
  if (!identical(site, "local") || is.null(source) ||
      !source %in% c("default", "test") || isTRUE(in_job) || !isTRUE(has_sbatch))
    return(NULL)
  paste0("No site was given, so the daemons would run on this machine. This ",
         "machine looks like a cluster login node: sbatch is on the PATH, and ",
         "the process is not inside a SLURM job. Give the site: --site-file or ",
         "--site <name> (R: site = read_site(...)) for SLURM workers, or --site local ",
         "(R: site = \"local\") to run here. Nothing was written.")
}

## ── `--sig-figs` (pure) ───────────────────────────────────────────────
##
## The path from the flag to `model$sample()`:
##
##   exec/run_sweep.R   parse_sweep_args()          -> args$sig_figs
##   exec/run_sweep.R   lb_sampling_override()      -> runtime$sampling
##   R/master.R:845     run_task_on_daemon()        uses runtime$sampling
##                                                  instead of
##                                                  sampling_for(cell, S)
##   R/worker.R:536     run_task()                  ad$fit_full(sampling=)
##   R/adapter.R:288    fit_full() / fit_fold()     fit_one_target()
##   R/fit.R:219        fit_one_target()            args$sig_figs
##   R/fit.R:223        do.call(model$sample, args)
##
## The override is complete on the master's side: the daemon reads no
## `runtime$sig_figs` key, and `run_task_on_daemon()` applies no
## precision setting of its own.

## Label of the CSV-precision override for the banner
##
## `"-"` when the flag is absent. Each cell then uses its registry
## value, and the banner shows no number.
##
## @param sig_figs `args$sig_figs`, `NA_integer_` when absent.
## @return A single string.
lb_sig_figs_label <- function(sig_figs) {
  if (length(sig_figs) != 1L || is.na(sig_figs)) "-" else format(as.integer(sig_figs))
}

## The sampler list one dispatch group runs with
##
## `NULL` unless `--sig-figs` was given, and `NULL` is what
## `run_task_on_daemon()` needs to keep resolving the sampler per cell
## through `sampling_for(cell, runtime$S)`. With the flag, the function
## returns the resolved list of that cell with `sig_figs` set, because
## `fit_one_target()` reads only `sampling$sig_figs`.
##
## The cell is required: a sampler list is per cell (`chains`,
## `adapt_delta` and `max_treedepth` differ across the registry). One
## list must not go to a dispatch group that holds two cells.
##
## @param cell cell id of the dispatch group.
## @param S draws of the dispatch group.
## @param sig_figs `args$sig_figs`; `NA_integer_` returns `NULL`.
## @param sampling_of resolver, `sampling_for()` by default (injected by
##   the tests).
## @return A sampler list, or `NULL`.
lb_sampling_override <- function(cell, S, sig_figs,
                                 sampling_of = sampling_for) {
  if (length(sig_figs) != 1L || is.na(sig_figs)) return(NULL)
  if (length(cell) != 1L || is.na(cell) || !nzchar(cell))
    stop("run_sweep.R: --sig-figs needs one cell per dispatch group")
  utils::modifyList(sampling_of(cell, S),
                    list(sig_figs = as.integer(sig_figs)))
}

## Dispatch-group key of every task
##
## One dispatch carries one sampler configuration. Without
## `--sig-figs` that is one `S` (the daemon resolves the rest per cell),
## so cells are grouped by `S`. With `--sig-figs` the master
## hands the daemon a ready sampler list, which is a per-cell object, so
## the key gains the cell.
##
## @param cells cell id of each task.
## @param S_of named integer vector, `S` per cell.
## @param sig_figs `args$sig_figs`.
## @return A character key per task.
lb_dispatch_keys <- function(cells, S_of, sig_figs = NA_integer_) {
  s <- as.character(S_of[cells])
  if (length(sig_figs) != 1L || is.na(sig_figs)) return(s)
  paste(s, cells, sep = "|")
}

## Split a dispatch-group key back into `S` and the cell
##
## @param key one key of [lb_dispatch_keys()].
## @return list with `S` (integer) and `cell` (`NA_character_` when the
##   key carries no cell).
lb_dispatch_key_parts <- function(key) {
  p <- strsplit(as.character(key), "|", fixed = TRUE)[[1L]]
  list(S = as.integer(p[[1L]]),
       cell = if (length(p) > 1L) p[[2L]] else NA_character_)
}

## The `key = value` lines of the effective-config banner
##
## Status scripts grep these lines out of the master log, so the key
## names are an interface. The environment lines
## (`git_sha`, `posterior`, `cmdstan`, `dev_deps`) stay in the main body.
## The lines here are a pure function of the parsed arguments and the
## plan, so the tests can check them.
##
## @param args result of [parse_sweep_args()].
## @param plan result of `.lb_plan_sweep_args()`.
## @return A character vector, one banner line per element.
lb_sweep_banner_lines <- function(args, plan) {
  c(sprintf("  models = %s", paste(args$models, collapse = ",")),
    sprintf("  methods = %s", paste(args$methods, collapse = ",")),
    ## The S of the cells: with `methods = "reference"` it is the
    ## reference S of each cell, not `args$S`.
    sprintf("  S = %s", lb_plan_S_label(args, plan)),
    sprintf("  reps = %d", args$reps),
    sprintf("  reps_from = %d", args$reps_from),
    ## The audit trail of the reduced-rep rule: `reps = 20` alone does
    ## not say whether the deviation was permitted.
    sprintf("  reps_source = %s  allow_reduced_reps = %s", args$reps_source,
            args$allow_reduced_reps),
    ## The IJ switch changes the task shape (one task per rep) and the
    ## columns of the output, so the banner shows it.
    sprintf("  ij_mcse = %s", args$ij_mcse),
    ## The CSV precision changes the draws that every estimator reads, so
    ## a finished sweep must say which precision produced it.
    sprintf("  sig_figs = %s", lb_sig_figs_label(args$sig_figs)),
    sprintf("  sampler = %s", lb_sampler_label(args$sampler_patch)),
    ## A method-config override changes what the methods compute, so a
    ## finished sweep must say which settings produced it.
    sprintf("  config = %s", lb_config_label(args$config)),
    sprintf("  tag = %s", if (nzchar(args$tag)) args$tag else "-"),
    sprintf("  root = %s", args$root),
    sprintf("  site = %s", args$site),
    sprintf("  workers = %d", plan$workers),
    sprintf("  walltime = %s", plan$time),
    sprintf("  mem = %s", plan$mem),
    sprintf("  cpus = %d", plan$cpus),
    sprintf("  job_name = %s", plan$job_name),
    sprintf("  tasks = %d", plan$n_tasks),
    sprintf("  claim_cpu_min = %.0f", plan$claim_cpu_min),
    sprintf("  test = %s  dry_run = %s", args$test, args$dry_run))
}

## The S of the planned cells for the banner: one value when all cells
## share it (the usual case), else a comma list; `args$S` without cells.
lb_plan_S_label <- function(args, plan) {
  s <- unique(vapply(plan$cells %||% list(), function(cl) as.integer(cl$S), integer(1)))
  if (!length(s)) return(format(args$S))
  paste(s, collapse = ",")
}

## The sweep-manifest payload of one cell
##
## `_sweep_manifest.json` is the record of what a sweep resolved to, so
## every launch option that changes the numbers belongs in it. Pure, and
## called once per cell by the main body.
##
## `sig_figs` is `NULL` (written as `null`) when the flag was absent;
## `cmdstan` uses the same convention. The manifest then says "no
## override", not "6".
##
## @param args result of [parse_sweep_args()].
## @param plan result of `.lb_plan_sweep_args()`.
## @param cl one element of `plan$cells`.
## @param rep_ids the rep ids of the launch.
## @return A named list for [write_sweep_manifest()].
lb_sweep_manifest_entry <- function(args, plan, cl, rep_ids) {
  e <- list(cells = cl$id, methods = cl$methods, S = cl$S, reps = args$reps,
            root = args$root, site = args$site,
            selection = list(models = args$models, methods = args$methods),
            reps_from = args$reps_from, rep_ids = range(rep_ids), tag = args$tag,
            workers = plan$workers, batch_size = cl$batch_size,
            n_folds = cl$n_folds, tasks = cl$tasks,
            time = plan$time, mem = plan$mem, cpus = plan$cpus,
            job_name = plan$job_name, claim_cpu_min = plan$claim_cpu_min,
            test = args$test, dry_run = args$dry_run,
            sig_figs = if (is.na(args$sig_figs)) NULL else args$sig_figs,
            config = args$config,
            cmdstan = if (is.na(args$cmdstan)) NULL else args$cmdstan,
            ## The sampler of the cell's fits (`lb_cell_sampler()`); a
            ## resume into this directory must use the same
            ## (`lb_sampler_conflict()`).
            sampler = lb_cell_sampler(args, cl),
            ## The method settings of this cell that change the reported
            ## values: the moment-matching tail rule. A resume with another
            ## value stops (`lb_mm_tail_conflict()`). NULL when no method of
            ## the cell has such a setting.
            method_settings = lb_sweep_method_settings(cl$methods, args$config),
            ## The finite-sample cap of the truncGPD fields; a resume into
            ## output of another cap stops (`lb_truncgpd_cap_conflict()`).
            truncgpd_cap = LB_TRUNCGPD_DEFAULT_CAP,
            ## A user cell: its model_entry() and, when it came from a cells
            ## file, the file and its md5, so that the definition of a
            ## finished sweep can be read back. NULL for a built-in cell.
            user_cell = lb_sweep_user_cell(args$user_cells, cl$id),
            ## The user methods of this cell: the definition of each one, so
            ## that a resume with another definition stops
            ## (`lb_user_method_conflict()`). NULL when the cell runs
            ## built-in methods only.
            user_methods = lb_sweep_user_methods(args$user_methods, cl$methods),
            ## A site of the user (`site_entry()`, `read_site()`): its fields
            ## and, from a site file, the file and its md5. NULL for a site
            ## name.
            site_def = lb_sweep_site_record(args$site_def),
            argv = args$argv)
  ## `--keep-draws`: the reps of this launch write a draws sidecar. The
  ## field is absent without the flag, so other manifests do not change.
  if (isTRUE(args$keep_draws)) e$keep_draws <- TRUE
  e
}

## The manifest record of a site entry, or NULL for a site name.
lb_sweep_site_record <- function(def) {
  if (is.null(def)) return(NULL)
  f <- attr(def, "file")
  list(entry = unclass(def)[names(def)], file = f %||% NULL,
       md5 = if (!is.null(f) && file.exists(f)) unname(tools::md5sum(f)) else NULL)
}

## The manifest record of one user cell, or NULL for a built-in cell.
lb_sweep_user_cell <- function(user_cells, id) {
  e <- (user_cells %||% list())[[id]]
  if (is.null(e)) return(NULL)
  f <- attr(user_cells, "file")
  list(entry = e, file = f %||% NULL,
       md5 = if (!is.null(f) && file.exists(f)) unname(tools::md5sum(f)) else NULL)
}

## ── Records of earlier output in the sweep manifest ───────────────────

## Carry the per-method records of earlier output into the manifest of
## this launch.
##
## `write_sweep_manifest()` replaces the manifest, and the entry of a
## launch describes the methods of that launch only. Without this
## merge, a launch of other methods into the same directory drops the
## records of the methods whose output stays in it, and the resume
## checks of a later launch then compare against nothing
## (`lb_mm_tail_conflict()` reads a missing tail rule as `"ess"`,
## `lb_user_method_conflict()` a missing user method as "not known").
##
## A record is carried when the output of the directory holds the
## `elpd_` column of its id and the entry of this launch has no record
## of that id. The records of this launch always win.
lb_sweep_carry_records <- function(dir, entry,
                                   fields = c("method_settings",
                                              "user_methods")) {
  if (!dir.exists(dir)) return(entry)
  mf <- file.path(dir, "_sweep_manifest.json")
  if (!file.exists(mf)) return(entry)
  old <- tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                  error = function(e) NULL)
  if (is.null(old)) return(entry)
  have <- .lb_arm_columns(dir)
  for (field in fields) {
    rec_old <- old[[field]]
    if (!is.list(rec_old) || !length(names(rec_old) %||% character(0))) next
    mine <- names(entry[[field]] %||% list())
    add <- Filter(function(id) !(id %in% mine) &&
                    sprintf("elpd_%s", id) %in% have, names(rec_old))
    if (length(add))
      entry[[field]] <- c(entry[[field]] %||% list(), rec_old[add])
  }
  entry
}

## ── Method settings in the sweep manifest ─────────────────────────────
##
## A method setting that changes the reported values must be recorded,
## so that a resume can compare it. The moment-matching methods have
## one: `tail_reff`, the PSIS tail length inside MM (`LB_MM_DEFAULTS`,
## METHODS.md §4). Every such method declares the key in its registry
## `config`, so the list below is derived and not written by hand.

## The ids among `methods` whose registry config declares `tail_reff`.
#' @noRd
.lb_tail_reff_ids <- function(methods)
  Filter(function(id)
    "tail_reff" %in% names((.lb_find_method(id) %||% list())$config %||% list()),
    unique(as.character(methods %||% character(0))))

## The tail rule that one method runs with in this launch: its registry
## config with the `--config` patch of the launch on top.
#' @noRd
.lb_method_tail_reff <- function(id, config = NULL) {
  cfg <- utils::modifyList((.lb_find_method(id) %||% list())$config %||% list(),
                           (config %||% list())[[id]] %||% list())
  as.character(cfg$tail_reff %||% LB_MM_DEFAULTS$tail_reff)
}

## The manifest record of the method settings of one cell, keyed by
## method id, or NULL when no method of the cell has one. `methods` are
## the resolved method ids of the cell, `config` the `--config` list of
## the launch (`lb_parse_config()`).
lb_sweep_method_settings <- function(methods, config = NULL) {
  ids <- .lb_tail_reff_ids(methods)
  if (!length(ids)) return(NULL)
  recs <- lapply(ids, function(id)
    list(tail_reff = .lb_method_tail_reff(id, config)))
  stats::setNames(recs, ids)
}

## Compare the moment-matching tail rule of a launch with the manifest
## of a sweep directory that already holds output of such a method.
## Returns `list(error)`, NULL or one message.
##
## The rule changes the reported elpd, MCSE and Pareto-k of every fold
## where MM runs, so one directory holds the output of one rule. A
## manifest that records no rule for a method belongs to output of the
## `"ess"` rule, and the comparison reads a missing record as `"ess"`.
## A directory without the `elpd_` column of the method does not stop
## the launch.
lb_mm_tail_conflict <- function(dir, cell, methods, config = NULL) {
  none <- list(error = NULL)
  ids <- .lb_tail_reff_ids(methods)
  if (!length(ids) || !dir.exists(dir)) return(none)
  if (!length(list.files(dir, pattern = LB_REP_OUTPUT_PATTERN))) return(none)
  have <- .lb_arm_columns(dir)
  ids <- Filter(function(id) sprintf("elpd_%s", id) %in% have, ids)
  if (!length(ids)) return(none)
  mf <- file.path(dir, "_sweep_manifest.json")
  old <- if (file.exists(mf))
           tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                    error = function(e) NULL)
  rec <- old$method_settings %||% list()
  was <- function(id) {
    v <- rec[[id]]$tail_reff
    if (is.null(v) || !length(v) || is.na(v[[1L]])) "ess" else as.character(v[[1L]])
  }
  differ <- Filter(function(id) !identical(was(id), .lb_method_tail_reff(id, config)),
                   ids)
  if (!length(differ)) return(none)
  shown <- paste(vapply(differ, function(id)
    sprintf("%s (%s in the directory, %s in this launch)", id, was(id),
            .lb_method_tail_reff(id, config)), character(1)), collapse = "; ")
  fix <- paste(sprintf("%s.tail_reff=%s", differ,
                       vapply(differ, was, character(1))), collapse = ",")
  none$error <- sprintf(
    paste0("%s: %s already holds output of another moment-matching tail rule: ",
           "%s. Use another tag, or give config \"%s\" ",
           "(--config %s) to keep the rule of the directory."),
    cell, dir, shown, fix, fix)
  none
}

## Compare the finite-sample cap of the truncGPD fields of this code
## (`LB_TRUNCGPD_DEFAULT_CAP`) with the cap that made the output of a
## sweep directory. Returns `list(error)` with NULL or one message.
##
## The cap changes every `mcse_truncgpd_*` and `bias_jensen_truncgpd_*`
## column and the folds that the moment-matching trigger of `brute_mm`
## selects, and the
## per-fold rows do not name the cap. So one directory holds the output
## of one cap. The manifest field `truncgpd_cap` records it; a manifest
## without the field belongs to output of the cap `S^k` (`"s_pow_k"`).
## A directory without truncGPD columns does not stop the launch.
lb_truncgpd_cap_conflict <- function(dir, cell) {
  none <- list(error = NULL)
  if (!dir.exists(dir)) return(none)
  if (!length(list.files(dir, pattern = LB_REP_OUTPUT_PATTERN))) return(none)
  have <- .lb_arm_columns(dir)
  if (!any(grepl("^(mcse|bias_jensen)_truncgpd_", have))) return(none)
  mf <- file.path(dir, "_sweep_manifest.json")
  old <- if (file.exists(mf))
           tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                    error = function(e) NULL)
  was <- old$truncgpd_cap
  was <- if (is.null(was) || !length(was) || is.na(was[[1L]])) "s_pow_k"
         else as.character(was[[1L]])
  if (identical(was, LB_TRUNCGPD_DEFAULT_CAP)) return(none)
  none$error <- sprintf(
    paste0("%s: %s already holds truncGPD output of the cap rule %s; this ",
           "code uses %s. Use another tag."),
    cell, dir, was, LB_TRUNCGPD_DEFAULT_CAP)
  none
}

## ── User methods in the sweep manifest ────────────────────────────────

## The manifest record of the user methods that a cell runs, keyed by
## id, or NULL when the cell runs built-in methods only. `ids` are the
## resolved method ids of the cell (`plan$cells[[i]]$methods`).
##
## The record describes the definition of the method without the entry
## itself: the kind, the component of a derived row, the columns, the
## configuration, the shared intermediates, the batch-size cost, the
## cell-total MCSE column, the methods file and the digest of the
## estimator (`.lb_method_md5()`; NA for a derived row, which has no
## `estimate` function). `lb_user_method_conflict()` compares a later
## launch with it.
lb_sweep_user_methods <- function(user_methods, ids) {
  um <- user_methods %||% list()
  ids <- as.character(ids)
  ## A derived audit row is not dispatched, so its id is not among the
  ## method ids of the cell. It is recorded when the cell runs its
  ## component, because the audit of this output can score it.
  mine <- Filter(function(id) {
    e <- um[[id]]
    if (identical(e$kind, "derived")) any(as.character(e$components) %in% ids)
    else id %in% ids
  }, names(um))
  if (!length(mine)) return(NULL)
  f <- attr(um, "file")
  recs <- lapply(mine, function(id) {
    e <- um[[id]]
    list(id = id, kind = e$kind %||% "estimator",
         ## The estimator of a derived row; NA for an estimator.
         components = as.character(e$components %||% NA_character_),
         columns = e$columns, config = e$config %||% list(),
         needs = e$needs %||% character(0), cost = e$cost %||% "fast",
         ## The cell-total MCSE column of the entry, for the record
         ## only: it changes the audit, not the per-fold values, so a
         ## resume with another value is not a conflict.
         mcse_total = e$mcse_total %||% NA_character_,
         ## The file of the list, else the file of the entry: a subset
         ## of a `read_methods()` result keeps only the second one.
         file = f %||% .lb_method_entry_file(e),
         estimate_md5 = .lb_method_md5(e))
  })
  stats::setNames(recs, mine)
}

## One value of a manifest record as text, so that the comparison below
## does not depend on the type that `jsonlite` reads back (an integer
## and a double of the same value give the same text).
.lb_json_txt <- function(x) {
  if (is.null(x) || !length(x)) return("none")
  as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null",
                                na = "null", digits = NA))
}

## The text of a manifest value after one round trip through JSON, so
## that both sides of a comparison carry the shape that
## `jsonlite::read_json(simplifyVector = TRUE)` returns. A nested list
## of one element reads back as a scalar, and a record held in memory
## would otherwise differ from the same record read from the file.
.lb_json_norm <- function(x) {
  txt <- .lb_json_txt(x)
  if (identical(txt, "none")) return(txt)
  rt <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = TRUE),
                 error = function(e) NULL)
  if (is.null(rt)) return(txt)
  .lb_json_txt(rt)
}

## The column names of one output file of a sweep directory: the first
## per-rep file, else the first fold checkpoint. `character(0)` when the
## directory holds neither, and when the file cannot be read.
.lb_arm_columns <- function(dir) {
  f <- utils::head(sort(list.files(dir, pattern = "^.+_rep[0-9]+\\.rds$",
                                   full.names = TRUE)), 1L)
  if (!length(f))
    for (d in sort(list.files(dir, pattern = "_rep[0-9]+_folds$",
                              full.names = TRUE))) {
      f <- utils::head(sort(list.files(d, pattern = "\\.rds$",
                                       full.names = TRUE)), 1L)
      if (length(f)) break
    }
  if (!length(f)) return(character(0))
  nm <- tryCatch(names(.lb_read_frame(f)), error = function(e) NULL)
  as.character(nm %||% character(0))
}

## Every column that a built-in method writes, including the
## `mm_<id>_applied` column of a composite.
.lb_builtin_columns <- function()
  unlist(lapply(METHOD_REGISTRY, function(e) {
    if (identical(e$kind, "composite"))
      c(e$columns, sprintf("mm_%s_applied", e$id))
    else e$columns
  }), use.names = FALSE)

## The columns of the user methods of a launch that another method
## already writes in the sweep directory. The id rule of
## `.lb_check_user_methods()` holds inside one call only: the id `is`
## can declare `elpd_is_raw`, the column of the method `is_raw` of
## another launch. `recs` are the records of this launch, `rec_old` the
## user-method records of the manifest. Returns one message per clash.
##
## A derived audit row writes no column of its own: its columns are
## columns of its component, so both sides keep the estimator records
## only. A record without a `kind` field comes from an older manifest
## and is an estimator.
.lb_user_column_clash <- function(recs, rec_old) {
  est_only <- function(x)
    Filter(function(r) !identical(as.character(r$kind %||% "estimator"),
                                 "derived"), x %||% list())
  recs <- est_only(recs)
  rec_old <- est_only(rec_old)
  builtin <- .lb_builtin_columns()
  out <- character(0)
  for (id in names(recs)) {
    cols <- as.character(recs[[id]]$columns)
    for (other in setdiff(names(rec_old), id)) {
      hit <- intersect(cols, as.character(rec_old[[other]]$columns))
      if (length(hit))
        out <- c(out, sprintf("%s (method %s here, method %s in the manifest)",
                              paste(hit, collapse = ", "), id, other))
    }
    hit <- intersect(cols, builtin)
    if (length(hit))
      out <- c(out, sprintf("%s (method %s here, a built-in method)",
                            paste(hit, collapse = ", "), id))
  }
  unique(out)
}

## Compare the user methods of a launch with the manifest of a sweep
## directory that already holds output. Returns `list(error, info)`,
## each NULL or one message.
##
## The error names every reason to use another tag:
##
##   * the manifest records another definition of a method that this
##     launch runs under the same id. A resume would put two estimators
##     in one column set. The comparison reads `estimate_md5`,
##     `columns`, `config` and `needs`: each one changes the numbers of
##     the output. The manifest records `cost`, `mcse_total` and `file`
##     without comparing them: `cost` sets the folds per task,
##     `mcse_total` changes the audit and not the stored values, and the
##     same estimator can come from another path. The comparison reads
##     the estimator records only: a derived audit row writes the
##     columns of its component, so the record of that estimator covers
##     them.
##   * the manifest records no definition of a method of this launch,
##     and the output of the directory carries the `elpd_` column of
##     that id. The estimator of those numbers is not known.
##   * a column of a user method of this launch is a column of another
##     method of the directory (`.lb_user_column_clash()`).
##
## The info line reports the remaining case: the manifest records no
## definition of a user method of this launch, and the output of the
## directory has no column of it. The launch adds a method to the
## directory, and its manifest records the definition for later
## launches.
##
## A manifest without `user_methods` and a launch without a user method
## both give no message.
lb_user_method_conflict <- function(dir, cell, methods, user_methods) {
  none <- list(error = NULL, info = NULL)
  recs <- lb_sweep_user_methods(user_methods, methods)
  if (is.null(recs) || !dir.exists(dir)) return(none)
  if (!length(list.files(dir, pattern = LB_REP_OUTPUT_PATTERN))) return(none)
  mf <- file.path(dir, "_sweep_manifest.json")
  old <- if (file.exists(mf))
           tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                    error = function(e) NULL)
  rec_old <- (old$user_methods %||% list())
  have <- .lb_arm_columns(dir)
  keys <- c("estimate_md5", "columns", "config", "needs")
  differ <- character(0)
  unknown <- character(0)
  added <- character(0)
  ## The estimator records only. A derived audit row has no `estimate`
  ## function and writes no column of its own, so the record of its
  ## component covers the values of the directory.
  recs <- Filter(function(r) !identical(r$kind, "derived"), recs)
  for (id in names(recs)) {
    o <- rec_old[[id]]
    if (is.null(o)) {
      if (sprintf("elpd_%s", id) %in% have) unknown <- c(unknown, id)
      else added <- c(added, id)
      next
    }
    bad <- Filter(function(k) !identical(.lb_json_norm(o[[k]]),
                                         .lb_json_norm(recs[[id]][[k]])), keys)
    if (length(bad))
      differ <- c(differ, sprintf("%s (%s)", id, paste(bad, collapse = ", ")))
  }
  clash <- .lb_user_column_clash(recs, rec_old)
  msgs <- character(0)
  if (length(differ))
    msgs <- c(msgs, sprintf(paste0("%s already holds output made with another ",
                                   "definition of method %s. A resume would put ",
                                   "two estimators in one column set; use another ",
                                   "tag."), dir, paste(differ, collapse = "; ")))
  if (length(unknown))
    msgs <- c(msgs, sprintf(paste0("%s already holds the column(s) %s, and its ",
                                   "manifest records no definition of method %s. ",
                                   "The estimator of those numbers is not known; ",
                                   "use another tag."), dir,
                            paste(sprintf("elpd_%s", unknown), collapse = ", "),
                            paste(unknown, collapse = ", ")))
  if (length(clash))
    msgs <- c(msgs, sprintf(paste0("%s records the column(s) %s under another ",
                                   "method id. Two estimators would write one ",
                                   "column; use another tag."), dir,
                            paste(clash, collapse = "; ")))
  out <- none
  if (length(msgs))
    out$error <- sprintf("%s: %s", cell, paste(msgs, collapse = " "))
  if (length(added))
    out$info <- sprintf(paste0("%s: %s holds no output of method %s; this launch ",
                               "adds it, and the manifest records its definition"),
                        cell, dir, paste(added, collapse = ", "))
  out
}

## Fold count of a cell, or `NA` when the cell data is not on this machine
##
## The plan needs the fold count to count tasks. A missing data file is
## not a reason to refuse to print a plan, so the plan uses one task per
## rep and gives a warning.
lb_fold_count <- function(spec) {
  spec <- resolve_model(spec)
  tryCatch({
    ad <- adapter_for(spec$class)
    as.integer(n_folds(spec, ad$load_data(spec)))
  }, error = function(e) NA_integer_)
}

## Folds per task. The rule is in `R/master.R::.lb_batch_size`, and
## `build_tasks()` applies it. This file calls the same function, so the
## printed plan is equal to the dispatched work. The local copy of the
## rule is used only when the package is installed without its internals.
##
## `all_folds` takes precedence over an explicit `--batch-size`, in the
## local copy and in the master. A method that needs every fold of the
## rep in one task (`needs = "all_folds"`, or `config$ij_mcse = TRUE`,
## also through `runtime$config`) builds its cell total across the folds
## of the task. A split rep gives a plausible number with no visible sign
## of the error, and `run_task()` refuses such a task. The plan must
## therefore report one task per rep, as the master dispatches, for any
## `--batch-size`. The local copy also applies the `runtime$config`
## override, because a sweep turns `cvbridge$ij_mcse` on through it
## without a registry edit.
.lb_plan_batch_size <- function(spec, ids, nf, batch_size, runtime) {
  if (is.na(nf)) return(1L)
  fn <- tryCatch(utils::getFromNamespace(".lb_batch_size", "loobench"),
                 error = function(e) NULL)
  if (!is.null(fn)) return(as.integer(fn(spec, ids, nf, batch_size, runtime)))
  cfg_ovr <- (runtime %||% list())$config %||% list()
  entries <- lapply(ids, function(id) {
    e <- .lb_find_method(id)
    cf <- cfg_ovr[[id]]
    if (is.list(cf)) e$config <- utils::modifyList(e$config %||% list(), cf)
    e
  })
  all_folds <- any(vapply(entries, function(e)
    "all_folds" %in% (e$needs %||% character(0)) ||
      isTRUE((e$config %||% list())$ij_mcse), logical(1)))
  if (all_folds) return(max(1L, nf))
  if (!is.null(batch_size)) return(as.integer(batch_size))
  if (all(vapply(entries, function(e) identical(e$cost, "fast"), logical(1))))
    return(max(1L, nf))
  max(1L, as.integer(ceiling(nf / 8L)))
}

.lb_time_minutes <- function(x) {
  p <- suppressWarnings(as.numeric(strsplit(as.character(x), ":", fixed = TRUE)[[1L]]))
  if (any(is.na(p))) return(NA_real_)
  switch(as.character(length(p)),
         "3" = p[1] * 60 + p[2] + p[3] / 60,
         "2" = p[1] * 60 + p[2],
         "1" = p[1],
         NA_real_)
}

.lb_max_time <- function(times) times[[which.max(vapply(times, .lb_time_minutes, numeric(1)))]]

## The walltime floor of a reference sweep, and the S at which it applies.
##
## The registry `resources$time` of a cell is the 4000-draw figure: the
## value is 12:00:00 for most cells, 24:00:00 for the two heaviest.
## A reference row runs at the canonical S = 16000, which is 4x the
## draws. The per-task walltime of a bridge-sampling reference scales
## with the draw count, so the registry figure is ~4x too small. A task
## that runs longer than its daemon gets SIGKILL at the walltime, and
## only the folds that already have a fold checkpoint stay. A higher
## floor costs queue priority (a longer job waits longer) and CPU-minute
## budget (the per-user `GrpTRESRunMins` limit). This cost is
## intentional, and the log line reports it.
LB_REFERENCE_S       <- 16000L
LB_REFERENCE_MIN_TIME <- "24:00:00"

.lb_mem_gb <- function(x) suppressWarnings(as.numeric(sub("[GgMm]$", "", x)))

.lb_max_mem <- function(mems) mems[[which.max(vapply(mems, .lb_mem_gb, numeric(1)))]]

## SLURM truncates the job name in `squeue`'s default width, so keep it
## to <= 12 characters. A status script that derives the job name from
## the cells must follow the same rule.
lb_job_name <- function(cells) {
  clean <- gsub("[^A-Za-z0-9]", "", cells)
  if (length(cells) == 1L) return(sprintf("lb_%s", substr(clean[1L], 1L, 8L)))
  sprintf("lb_%sx%d", substr(clean[1L], 1L, 5L), length(cells))
}

## Plan one sweep without touching the cluster or the results tree
##
## @param args result of [parse_sweep_args()].
## @param fold_count function `(spec)` returning the cell's fold count.
## @return A list with the per-cell plan, the task count, the pool size,
##   the SLURM resources and the CPU-minute claim
##   (`workers x cpus x walltime_min`, compared with the per-user
##   SLURM CPU-minute budget `GrpTRESRunMins`).
.lb_plan_sweep_args <- function(args, fold_count = lb_fold_count) {
  warn <- character(0)
  ## The plan must see the same runtime that the master dispatches with,
  ## because `.lb_batch_size()` reads `runtime$config`: with `--ij-mcse`
  ## on, `cvbridge` needs every fold of the rep in one task, and this
  ## takes precedence over an explicit `--batch-size`.
  runtime <- list(batch_size = if (is.na(args$batch_size)) NULL else args$batch_size,
                  config = lb_ij_config(args$config, args$ij_mcse))
  ## Each cell returns its plan and its own warning; the collection is
  ## below. A warning written into `warn` from inside the call would
  ## depend on the order in which `lapply()` evaluates the cells.
  built <- lapply(args$models, function(id) {
    spec    <- resolve_model(id)
    methods <- resolve_methods(args$methods, spec)
    if (!length(methods))
      stop(sprintf("plan_sweep: no method resolves on cell %s for --methods %s",
                   id, paste(args$methods, collapse = ",")))
    S <- if (args$reference_mode) as.integer(spec$reference$S %||% args$S)
         else as.integer(args$S)
    entries <- .lb_method_set()[methods]
    slow    <- any(vapply(entries, function(e) identical(e$cost, "slow"), logical(1)))
    nf <- as.integer(fold_count(spec))
    bs <- .lb_plan_batch_size(spec, methods, nf,
                              if (is.na(args$batch_size)) NULL else args$batch_size,
                              runtime)
    n_batches <- if (args$test) 1L
                 else if (is.na(nf)) 1L
                 else length(partition_folds(nf, bs))
    list(cell = list(id = id, spec = spec, methods = methods, S = S, n_folds = nf,
                     batch_size = as.integer(bs), n_batches = as.integer(n_batches),
                     cost = if (slow) "slow" else "fast",
                     week_long = isTRUE(spec$week_long),
                     tasks = as.integer(n_batches) * as.integer(args$reps),
                     resources = spec$resources),
         warn = if (is.na(nf))
                  sprintf("%s: fold count unknown (cell data absent); planning 1 task per rep",
                          id))
  })
  cells <- lapply(built, `[[`, "cell")
  names(cells) <- args$models
  warn <- c(warn, unlist(lapply(built, `[[`, "warn"), use.names = FALSE))

  n_tasks <- sum(vapply(cells, function(c) c$tasks, integer(1)))
  time <- if (!is.na(args$time)) args$time
          else .lb_max_time(lapply(cells, function(c) c$resources$time))

  ## Reference rows at the canonical S get a walltime floor. An explicit
  ## `--time` is the user's decision and is never overridden, but a
  ## `--time` below the floor gives a warning. With it, SIGKILL stops
  ## every long task before its last folds.
  notes <- character(0)
  big_ref <- vapply(cells, function(c) isTRUE(args$reference_mode) &&
                      !isTRUE(args$test) && !is.na(c$S) &&
                      c$S >= LB_REFERENCE_S, logical(1))
  if (any(big_ref)) {
    floor_min <- .lb_time_minutes(LB_REFERENCE_MIN_TIME)
    if (is.na(args$time) && .lb_time_minutes(time) < floor_min) {
      notes <- c(notes, sprintf(paste0("reference row(s) %s at S >= %d: ",
                                       "walltime raised %s -> %s (per-task ",
                                       "wall scales ~4x with the draw count)"),
                                paste(names(cells)[big_ref], collapse = ","),
                                LB_REFERENCE_S, time, LB_REFERENCE_MIN_TIME))
      time <- LB_REFERENCE_MIN_TIME
    } else if (!is.na(args$time) && .lb_time_minutes(time) < floor_min) {
      warn <- c(warn, sprintf(paste0("--time %s is below the %s floor for a ",
                                     "reference row at S >= %d; a task that ",
                                     "runs longer than its daemon loses all work ",
                                     "after its last fold checkpoint"),
                              time, LB_REFERENCE_MIN_TIME, LB_REFERENCE_S))
    }
  }
  mem  <- if (!is.na(args$mem)) args$mem
          else .lb_max_mem(lapply(cells, function(c) c$resources$mem))
  cpus <- if (!is.na(args$cpus)) args$cpus
          else max(vapply(cells, function(c) as.integer(c$resources$cpus), integer(1)))
  workers <- if (!is.na(args$workers)) args$workers else min(n_tasks, LB_WORKER_CAP)
  workers <- max(1L, as.integer(workers))
  walltime_min <- .lb_time_minutes(time)

  list(cells = cells, cell_ids = args$models, n_tasks = as.integer(n_tasks),
       workers = workers, time = time, mem = mem, cpus = as.integer(cpus),
       walltime_min = walltime_min,
       claim_cpu_min = workers * as.integer(cpus) * walltime_min,
       job_name = if (!is.na(args$job_name)) args$job_name else lb_job_name(args$models),
       rep_ids = seq.int(args$reps_from, length.out = args$reps),
       week_long = vapply(cells, function(c) c$week_long, logical(1)),
       notes = notes, warnings = warn)
}

## Fold checkpoints under a results root, for the inode budget
##
## A scratch file system can have an inode quota (for example about
## 1 M inodes) that is mostly used (for example 76 % used, ~250 k free). One fold
## checkpoint is one inode, and the largest cells write 1000 folds x 100
## reps. Thus one unpruned cell can use 100 k of the free inodes. The
## launch banner prints the count. A count above `warn_at` gives a
## warning, not a refusal: the sweep can resume into a tree that its own
## progressive assembly prunes soon.
##
## It is fast enough to run at launch (one `list.files()` walk). It is
## the only code in this file that knows the checkpoint file name; keep
## the pattern identical to `R/io.R::fold_ckpt_path()`.
##
## @param root Results root.
## @param warn_at Threshold for the warning.
## @return A list with `n` and `warn` (`TRUE` when `n > warn_at`).
lb_ckpt_inodes <- function(root, warn_at = 150000L) {
  n <- if (!is.character(root) || length(root) != 1L || !dir.exists(root)) 0L
       else length(list.files(root, pattern = "^fold[0-9]+\\.rds$",
                              recursive = TRUE))
  list(n = as.integer(n), warn = n > as.integer(warn_at),
       warn_at = as.integer(warn_at))
}

## Refuse a launch that would put two column sets in one sweep directory
##
## A rep is done when its per-rep file has `n_folds` rows and every
## `elpd_*` column of the sweep's methods (`.lb_per_rep_ok()`). Such a
## file can lack a diagnostic column that the method schema has. A
## new rep is assembled with the full [schema_for()] set, and
## [load_sweep()] refuses a directory whose per-rep files have two
## column sets. So a launch that adds reps next to such a file makes an
## arm that the audit cannot read. The main body calls this check after
## the tasks are built and before any task is dispatched.
##
## A complete arm (`n_todo = 0`) is not refused: the launch computes
## nothing, and the directory keeps one column set.
##
## @param cell Cell id, for the message.
## @param dir The cell's sweep directory.
## @param cols The sweep schema, `schema_for(methods)`.
## @param n_folds Fold count of the cell.
## @param n_todo Reps of the cell that this launch computes.
## @return `NULL` when the launch is safe, else one message.
lb_mixed_schema_msg <- function(cell, dir, cols, n_folds, n_todo) {
  if (n_todo < 1L || !length(cols) || !dir.exists(dir)) return(NULL)
  files <- list.files(dir, pattern = "^.+_rep[0-9]+\\.rds$", full.names = TRUE)
  other <- lapply(files, function(p) {
    if (!.lb_per_rep_ok(p, n_folds, cols)) return(NULL)
    nm <- names(.lb_read_frame(p))
    if (setequal(nm, cols)) return(NULL)
    list(miss = setdiff(cols, nm), extra = setdiff(nm, cols))
  })
  other <- Filter(Negate(is.null), other)
  if (!length(other)) return(NULL)
  or_none <- function(x) {
    if (!length(x)) return("-")
    if (length(x) > 6L)
      return(sprintf("%s, ... (%d more)", paste(x[1:6], collapse = ", "),
                     length(x) - 6L))
    paste(x, collapse = ", ")
  }
  miss <- unique(unlist(lapply(other, `[[`, "miss")))
  extra <- unique(unlist(lapply(other, `[[`, "extra")))
  sprintf("%s: %d per-rep file(s) in %s have another column set than the schema of the methods (missing: %s; extra: %s), and this launch computes %d more rep(s). load_sweep() refuses a directory with two column sets. Use a new --tag, or move the %d old file(s) out of the directory so that the launch computes them again.",
          cell, length(other), dir, or_none(miss), or_none(extra), n_todo,
          length(other))
}

## Exit status of a finished sweep
##
## Pure, and unit-tested with [parse_sweep_args()] and `.lb_plan_sweep_args()`,
## because the caller of a sweep is a shell script and the status is the
## only thing it can act on:
##
## * `0`: every requested rep is on disk;
## * `1`: broken. A task failed, or nothing completed, or `--test` saw a
##   schema violation. Needs a diagnosis;
## * `2`: partial. No task failed, but reps are missing. Needs the same
##   command again, which resumes.
##
## The caller acts differently on 1 and 2. If a partial sweep exits 0,
## a half-finished cell is reported as complete.
##
## `--test` dispatches only the first fold batch of each rep, so its reps
## are missing by construction, and every correct smoke test would exit
## 2. The schema report therefore gives the result of a `--test` sweep.
##
## @param n_fail Tasks that failed (not walltime declines).
## @param n_done_total Per-rep files present, over every cell.
## @param n_missing Requested reps without a per-rep file.
## @param test Was this a `--test` sweep?
## @param schema_ok Did every sampled frame pass [assert_schema()]?
## @return `0L`, `1L` or `2L`.
sweep_exit_status <- function(n_fail, n_done_total, n_missing, test = FALSE,
                              schema_ok = TRUE) {
  if (n_fail > 0L) return(1L)
  if (n_done_total == 0L && !test) return(1L)
  if (test && !schema_ok) return(1L)
  if (n_missing > 0L && !test) return(2L)
  0L
}

## ── Helpers used by the main body only ────────────────────────────────

## The package git SHA, "unknown" outside a checkout.
lb_git_sha <- function(dir = ".") {
  out <- suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(dir), "rev-parse", "--short", "HEAD"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) character(0)))
  if (length(out) >= 1L && nzchar(out[[1L]])) out[[1L]] else "unknown"
}

## One per-fold frame of a cell, for the schema report: the assembled
## per-rep file when it exists, else the newest fold checkpoint (in
## `--test` only the first batch was dispatched, so nothing is assembled).
.lb_rows_of <- function(obj) {
  if (is.data.frame(obj)) return(obj)
  if (is.list(obj) && is.data.frame(obj$rows)) return(obj$rows)
  obj
}

.lb_sample_frame <- function(dir, spec, rep_ids) {
  for (r in rep_ids) {
    p <- per_rep_path(dir, spec, r)
    if (file.exists(p))
      return(list(path = p, df = .lb_rows_of(.lb_read_frame(p, spec))))
  }
  ck <- Sys.glob(file.path(dir, sprintf("%s_rep*_folds", spec$id), "fold*.rds"))
  if (!length(ck)) return(NULL)
  p <- ck[[length(ck)]]
  list(path = p, df = .lb_rows_of(.lb_read_frame(p, spec)))
}

