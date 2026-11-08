#!/usr/bin/env Rscript
## smoke_estimators.R --- estimator smoke test: every estimator of one
## cell, on a real fit.
##
## Runs the requested methods on the first `--folds` folds of one cell,
## through the call that the worker makes:
##
##   .lb_find_method(m)$estimate(ad, spec, full, fold,
##                               .lb_find_method(m)$config,
##                               rep_id, sampling, memo)
##
## `.lb_find_method()` reads the built-in registry and the methods of a
## `--methods-file`, so a method of the caller runs here as a built-in
## method does.
##
## One memo is shared by every method and every fold, so the fold
## refits, the mixture fits, the marginal fits and the integrated
## generated-quantities pass run once. `run_task()` builds the
## memo per fold (`R/memo.R`), so this script costs less
## than the worker for the cell-level methods (`mixis*`, `psis_marg`,
## `mlbridge_marg`, `cvbridge_marg`). The script tests the estimator
## code; it does not measure the cost of the worker.
##
## Every method call is wrapped in `tryCatch()`. The smoke test finds
## which estimators fail on a real fit, so one error must not hide the
## other methods: the script records the message and continues the loop.
## The exit status is 1 when a method fails or the schema check fails,
## after everything is printed.
##
## Usage:
##   Rscript exec/smoke_estimators.R --cell sleep --methods psis,cvbridge
##                                   [--S 400] [--folds 3] [--out DIR]
##                                   [--methods-file FILE]
##
## `--methods` accepts `,` and `+` as separators (a comma inside an
## `sbatch --export` value is the variable separator, so `make smoke-est`
## sends `a+b+c`) and the [resolve_methods()] keywords `headline` and
## `reference`.
##
## `--methods-file FILE` registers the `method_entry()` methods of FILE
## (`read_methods()`) before the ids are resolved, so `--methods` can
## name them. The flag registers; it selects nothing.
##
## The smoke test matrix:
##
##   sleep              cvbridge,cvbridge_mmall,brute,brute_mm,
##                      psis,psis_mm,mixis,mixis_bal,psis_int_an
##   sleep_group        psis,psis_int_an,mixis,cvbridge
##   Mh_data-Mh_model   psis,psis_mm,mixis,brute,cvbridge
##   gcse_bb_group      psis_int_qu,psis_int_la
##   roaches            psis_marg
##   pupil_sigma_group  mlbridge_marg,cvbridge_marg
##
## `psis_int_la_isc` (`R/est_isc.R`) is not in the matrix. To smoke-test it,
## run it on the `gcse_bb_group` cell.
##
## Run on Cluster via `make smoke-est CELL=<cell> METHODS=<a+b>` (never on
## the local machine: the full fit, the fold refits and the mixture fits take
## minutes; long jobs run on the cluster).

## ── Arguments ──────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL    <- arg("--cell", NA_character_)
METHODS <- arg("--methods", "headline")
METHODS_FILE <- arg("--methods-file", NA_character_)
S       <- as.integer(arg("--S", "400"))
NFOLDS  <- as.integer(arg("--folds", "3"))
OUT     <- arg("--out", file.path("refs_loobench", "_smoke"))
REP_ID  <- 1L
if (is.na(CELL))
  stop(paste0("usage: smoke_estimators.R --cell <id> [--methods a,b] ",
              "[--methods-file FILE] [--S N] [--folds k] [--out DIR]"))

## ── Package + dev deps ─────────────────────────────────────────────────

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
dev <- lb_load_dev_deps()
lb_log("dev deps from source: %s",
       paste(sprintf("%s=%s", names(dev), dev), collapse = " "))
## The methods of the caller, registered before the ids are resolved.
if (!is.na(METHODS_FILE)) {
  .my <- read_methods(METHODS_FILE)
  .lb_push_methods(.my)
  lb_log("methods file %s: %d method(s): %s", attr(.my, "file"), length(.my),
         paste(names(.my), collapse = ", "))
}
lb_log("cmdstan %s at %s", cmdstanr::cmdstan_version(), cmdstanr::cmdstan_path())

## ── Cell, methods, sampler ─────────────────────────────────────────────

t0   <- Sys.time()
spec <- resolve_model(CELL)
ad   <- adapter_for(spec$class)
data <- ad$load_data(spec)
nf   <- n_folds(spec, data)
samp <- sampling_for(spec, S = S)
ids  <- strsplit(METHODS, "[,+[:space:]]+")[[1L]]
ids  <- ids[nzchar(ids)]
if (length(ids) == 0L) stop("smoke_estimators.R: --methods is empty")
## `resolve_methods(ids, spec)` expands the keywords and the composites
## and refuses a method that is not valid on this cell's class and fold
## kind, which is the same check the master makes.
methods <- resolve_methods(ids, spec)
folds   <- seq_len(min(NFOLDS, nf))
lb_log("%s: class=%s fold_kind=%s n_obs=%d n_folds=%d S=%d chains=%d",
       CELL, spec$class, spec$fold_kind, ad$n_obs(spec, data), nf, S,
       samp$chains)
lb_log("methods (%d): %s", length(methods), paste(methods, collapse = " "))
lb_log("folds: %s  out: %s", paste(folds, collapse = ","), OUT)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## ── The full fit and the shared memo ───────────────────────────────────

full <- ad$fit_full(spec, rep_id = REP_ID, sampling = samp, data = data)
lb_log("full fit: init=%s divergent=%d max_treedepth=%d min_ebfmi=%.3f draws=%s log_lik=%s",
       full$diag$init_kind, full$diag$n_divergent, full$diag$n_max_treedepth,
       full$diag$min_ebfmi, paste(dim(full$draws), collapse = "x"),
       if (is.null(full$log_lik)) "NULL"
       else paste(dim(full$log_lik), collapse = "x"))
memo <- memo_new()

## ── Reporting helpers ──────────────────────────────────────────────────

## `sprintf()` on one scalar column, tolerant of NULL, NA and a
## non-numeric value.
num_or_na <- function(x, fmt = "%.4f") {
  v <- suppressWarnings(as.numeric(x))
  if (length(v) == 0L || is.na(v[1L])) return("NA")
  sprintf(fmt, v[1L])
}

## The compact per-method line: the point estimate, its MCSE, the
## method's diagnostic and the MM flag when the method has one.
## `k_cvbridge` and `k_cvbridge_mmall` are the cross-density gap in nats,
## not a Pareto-k (`R/est_bridge.R` §"DIAGNOSTIC CONVENTION"), so they
## are labeled `gap`.
report_columns <- function(out, id) {
  parts <- c(sprintf("elpd=%s", num_or_na(out[[sprintf("elpd_%s", id)]])),
             sprintf("mcse=%s", num_or_na(out[[sprintf("mcse_%s", id)]])))
  k_col <- out[[sprintf("k_%s", id)]]
  if (!is.null(k_col)) {
    k_label <- if (id %in% c("cvbridge", "cvbridge_mmall")) "gap" else "k"
    parts <- c(parts, sprintf("%s=%s", k_label, num_or_na(k_col)))
  }
  applied <- out[[sprintf("mm_%s_applied", id)]]
  if (!is.null(applied))
    parts <- c(parts, sprintf("mm=%s", if (isTRUE(applied)) "yes" else "no"))
  engine <- out[["la_isc_engine_used"]]
  if (!is.null(engine))
    parts <- c(parts, sprintf("engine=%s", as.character(engine)[1L]))
  paste(parts, collapse = " ")
}

## `rbind()` refuses frames with different columns, and a method that
## fails on one fold only contributes its columns to the other folds.
rbind_fill <- function(dfs) {
  dfs <- Filter(function(d) !is.null(d) && nrow(d) > 0L, dfs)
  if (length(dfs) == 0L) return(NULL)
  cols <- unique(unlist(lapply(dfs, names), use.names = FALSE))
  filled <- lapply(dfs, function(d) {
    for (nm in setdiff(cols, names(d))) d[[nm]] <- NA
    d[, cols, drop = FALSE]
  })
  do.call(rbind, filled)
}

## ── One method on one fold ─────────────────────────────────────────────

errors  <- list()
timings <- list()

run_method <- function(id, fold) {
  entry <- .lb_find_method(id)
  t_m <- Sys.time()
  out <- tryCatch(
    entry$estimate(ad, spec, full, fold, entry$config, REP_ID, samp, memo),
    error = function(e) structure(conditionMessage(e), class = "lb_smoke_error"))
  wall <- as.numeric(difftime(Sys.time(), t_m, units = "secs"))
  failed <- inherits(out, "lb_smoke_error")
  timings[[length(timings) + 1L]] <<- list(method = id, fold = as.integer(fold),
                                           wall = wall, ok = !failed)
  if (failed) {
    errors[[length(errors) + 1L]] <<- list(method = id, fold = as.integer(fold),
                                           message = as.character(out))
    lb_log("%-16s fold %d: ERROR %s (%.1f s)", id, fold, as.character(out), wall)
    return(NULL)
  }
  lb_log("%-16s fold %d: %s (%.1f s)", id, fold, report_columns(out, id), wall)
  out
}

## ── The key columns of one fold row ────────────────────────────────────

## `fit_mix_init_kind` is NA unless a mixis method ran: `est_mixis`
## caches its fit under `"mixture_fit"` and `est_mixis_bal` under
## `"mixture_fit_bal"` (`R/est_mixis.R`).
mix_init_kind <- function(memo) {
  for (key in c("mixture_fit", "mixture_fit_bal")) {
    if (!memo_has(memo, key)) next
    bundle <- memo_get(memo, key, function() NULL)
    init <- bundle$diag$init_kind
    if (!is.null(init)) return(as.character(init)[1L])
  }
  NA_character_
}

key_columns <- function(fold) {
  d <- full$diag
  list(cell = spec$id, rep_id = REP_ID, fold = as.integer(fold), S = S,
       fit_full_n_divergent = as.integer(d$n_divergent),
       fit_full_n_max_treedepth = as.integer(d$n_max_treedepth),
       fit_full_min_ebfmi = as.numeric(d$min_ebfmi),
       fit_full_init_kind = as.character(d$init_kind),
       fit_mix_init_kind = mix_init_kind(memo))
}

## ── The fold loop ──────────────────────────────────────────────────────

fold_frames <- list()
schema_ok <- TRUE
for (k in folds) {
  lb_log("── %s fold %d ──", CELL, k)
  rows <- lapply(methods, function(m) run_method(m, k))
  ok_rows <- Filter(Negate(is.null), rows)
  key_df <- as.data.frame(key_columns(k), stringsAsFactors = FALSE)
  df <- if (length(ok_rows)) cbind(key_df, bind_method_rows(ok_rows)) else key_df
  ctx <- sprintf("%s rep%03d fold%d", spec$id, REP_ID, k)
  if (!isTRUE(assert_schema(df, methods, ctx = ctx, out_dir = OUT)))
    schema_ok <- FALSE
  fold_frames[[length(fold_frames) + 1L]] <- df
}

## ── Summary ────────────────────────────────────────────────────────────

status_of <- function(id, fold) {
  hit <- Filter(function(t) identical(t$method, id) &&
                  identical(t$fold, as.integer(fold)), timings)
  if (length(hit) == 0L) return("-")
  if (isTRUE(hit[[1L]]$ok)) "ok" else "ERR"
}

wall_of <- function(id) {
  w <- vapply(Filter(function(t) identical(t$method, id), timings),
              function(t) as.numeric(t$wall), numeric(1))
  if (length(w) == 0L) NA_real_ else sum(w)
}

lb_log("── status: method x fold (%d methods, %d folds) ──",
       length(methods), length(folds))
lb_log("%-18s %s %8s", "method",
       paste(sprintf("f%-4d", folds), collapse = " "), "wall_s")
for (m in methods)
  lb_log("%-18s %s %8.1f", m,
         paste(sprintf("%-5s", vapply(folds, function(k) status_of(m, k),
                                      character(1))), collapse = " "),
         wall_of(m))

n_err <- length(errors)
if (n_err > 0L) {
  lb_log("── %d error(s) ──", n_err)
  for (e in errors) lb_log("%s fold %d: %s", e$method, e$fold, e$message)
}
keys <- ls(memo)
lb_log("memo keys (%d): %s", length(keys),
       if (length(keys)) paste(keys, collapse = " ") else "<none>")

## ── Record ─────────────────────────────────────────────────────────────

rows_df <- rbind_fill(fold_frames)
wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
out <- list(cell = CELL, S = S, rep_id = REP_ID, folds = folds,
            methods = methods, rows = rows_df, errors = errors,
            timings = timings, memo_keys = keys, full_diag = full$diag,
            sampling = samp, schema_ok = schema_ok, n_errors = n_err,
            wall_sec = wall, created = Sys.time())
path <- safe_saveRDS(out, file.path(OUT, sprintf("smoke_est_%s_S%d.rds", CELL, S)))
lb_log("wrote %s (%d row(s) x %d column(s)) in %.0f s", path,
       if (is.null(rows_df)) 0L else nrow(rows_df),
       if (is.null(rows_df)) 0L else ncol(rows_df), wall)

if (n_err > 0L || !isTRUE(schema_ok)) {
  lb_log("SMOKE-EST FAIL %s: %d errors%s", CELL, n_err,
         if (!isTRUE(schema_ok)) ", schema violation" else "")
  quit(status = 1L)
}
lb_log("SMOKE-EST OK %s", CELL)
