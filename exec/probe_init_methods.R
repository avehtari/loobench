#!/usr/bin/env Rscript
## probe_init_methods.R --- measure where a fit's `$init_model_methods()`
## spends its time, and check the methods (cmdstanr v0.9 vs v1.0).
##
## Standalone: needs only cmdstanr (and its Rcpp, processx, withr) and
## CmdStan's `examples/bernoulli`. It does not load loobench, so it also
## runs on another machine. Its fits run at the CmdStan default CSV
## precision: the bernoulli model has one unbounded parameter, so the
## probe needs no `sig_figs` of its own.
##
##   Rscript probe_init_methods.R --mode v10 [--label v10_dev]  # cmdstanr >= 1.0
##   Rscript probe_init_methods.R --mode v09_permodel  # 0.9, compile_model_methods = TRUE
##   Rscript probe_init_methods.R --mode v09_perfit    # 0.9, default: each fit builds the methods
##
## Output lines (<label> defaults to <mode>):
##   INFO  <label> ...                       environment
##   TIME  <label> <step> <seconds>          one timed step
##   CHECK <label> PASS|FAIL <what> <detail> one correctness check
##   SHELL <seconds> <command>               one $(shell) of `make print-CXXFLAGS`
##   FUN   <label> <function> <n> <seconds>  traced calls during one further init
##   PROF  <label> <function> <seconds>      Rprof total time, same init

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
MODE   <- arg("--mode", "v10")
LABEL  <- arg("--label", MODE)
N_FITS <- as.integer(arg("--fits", "4"))
if (!MODE %in% c("v10", "v09_permodel", "v09_perfit"))
  stop("--mode must be v10, v09_permodel or v09_perfit")

suppressPackageStartupMessages(library(cmdstanr))
CS <- asNamespace("cmdstanr")
CMDSTAN <- cmdstan_path()
N_FAIL <- 0L

info <- function(fmt, ...) cat(sprintf("INFO %s %s\n", LABEL, sprintf(fmt, ...)))
## Returns the elapsed seconds. Assign inside `expr` to keep a value:
## the promise is evaluated in the caller's frame.
tm <- function(step, expr) {
  t <- system.time(force(expr))[["elapsed"]]
  cat(sprintf("TIME %s %s %.3f\n", LABEL, step, t))
  invisible(t)
}
check <- function(what, ok, detail = "") {
  if (!isTRUE(ok)) N_FAIL <<- N_FAIL + 1L
  cat(sprintf("CHECK %s %s %s %s\n", LABEL, if (isTRUE(ok)) "PASS" else "FAIL", what, detail))
}

fs_type <- tryCatch(system2("stat", c("-f", "-c", "%T", CMDSTAN), stdout = TRUE,
                            stderr = FALSE), error = function(e) "?", warning = function(w) "?")
info("cmdstanr %s (%s); Rcpp %s; %s", packageVersion("cmdstanr"),
     find.package("cmdstanr"), packageVersion("Rcpp"), R.version.string)
info("RcppParallel %s", tryCatch(as.character(packageVersion("RcppParallel")),
                                 error = function(e) "not installed"))
info("cmdstan %s at %s (filesystem %s)", cmdstan_version(), CMDSTAN, paste(fs_type, collapse = ""))
info("node %s; os %s; container %s; tempdir %s", Sys.info()[["nodename"]],
     Sys.info()[["sysname"]],
     Sys.getenv("APPTAINER_NAME", Sys.getenv("SINGULARITY_NAME", "none")), tempdir())

# ── 1. The make calls of rcpp_source_stan(), alone ──
## These variables are read on every build of the methods. The first one
## is read in check_sundials_fpic(), which runs on Linux only.
FLAGS <- c("CPPFLAGS_SUNDIALS", "CXXFLAGS", "CPPFLAGS", "LDLIBS", "LIBSUNDIALS",
           "TBB_TARGETS", "LDFLAGS_TBB", "SUNDIALS_TARGETS")
t_flags <- vapply(FLAGS, function(f)
  tm(sprintf("make_print_%s", f), CS$get_cmdstan_flags(f)), numeric(1))
cat(sprintf("TIME %s make_print_sum8 %.3f\n", LABEL, sum(t_flags)))
## A cmdstanr with `flag_names` reads several names in one make call.
if ("flag_names" %in% names(formals(CS$get_cmdstan_flags))) {
  tm("make_print_7_in_one_call", v7 <- CS$get_cmdstan_flags(FLAGS[-1]))
  v1 <- vapply(FLAGS[-1], function(f) CS$get_cmdstan_flags(f), character(1))
  check("one_call_equals_7_calls", identical(unname(v7), unname(v1)))
}
tm("make_local_read", cmdstan_make_local())
tm("spawn_true_x8", for (i in 1:8) processx::run("true"))

## Every $(shell ...) that one `make -s print-CXXFLAGS` runs, timed by a
## logging SHELL. Linux only (`date +%N`).
if (identical(Sys.info()[["sysname"]], "Linux")) {
  log_file <- file.path(tempdir(), "make_shell.log")
  wrapper <- file.path(tempdir(), "logsh")
  writeLines(c(
    "#!/bin/bash",
    "s=$(date +%s.%N)",
    "/bin/sh \"$@\"",
    "rc=$?",
    "e=$(date +%s.%N)",
    "awk -v s=\"$s\" -v e=\"$e\" -v c=\"$*\" 'BEGIN { printf \"%.3f\\t%s\\n\", e - s, c }' >> \"$LOGSH_FILE\"",
    "exit $rc"), wrapper)
  Sys.chmod(wrapper, "755")
  tm("make_print_CXXFLAGS_logged", withr::with_envvar(c(LOGSH_FILE = log_file),
    processx::run("make", c("-s", paste0("SHELL=", wrapper), "print-CXXFLAGS"),
                  wd = CMDSTAN)))
  sh <- if (file.exists(log_file)) readLines(log_file) else character(0)
  info("one make print-CXXFLAGS ran %d $(shell) commands, %.3f s in total", length(sh),
       sum(as.numeric(sub("\t.*$", "", sh))))
  for (l in sh) cat(sprintf("SHELL %s\n", substr(gsub("\\s+", " ", l), 1, 150)))
}

# ── 2. Model and fits ──
work <- file.path(tempdir(), "probe_init")
dir.create(work, showWarnings = FALSE)
stan <- file.path(work, "bernoulli.stan")
invisible(file.copy(file.path(CMDSTAN, "examples", "bernoulli", "bernoulli.stan"), stan))
DATA_10 <- file.path(CMDSTAN, "examples", "bernoulli", "bernoulli.data.json")
DATA_20 <- file.path(work, "bernoulli20.data.json")
write_stan_json(list(N = 20L, y = rep(c(0L, 1L), 10L)), DATA_20)
## log_prob at unconstrained 0 (theta = 0.5), Jacobian included:
## N * log(0.5) + log(0.5 * 0.5); the beta(1, 1) prior adds 0.
lp_expect <- function(n) n * log(0.5) + log(0.25)

tm("compile", mod <- switch(MODE,
  v10          = cmdstan_model(stan),
  v09_permodel = cmdstan_model(stan, force_recompile = TRUE, compile_model_methods = TRUE),
  v09_perfit   = cmdstan_model(stan, force_recompile = TRUE)))
fit_k <- function(k, data = DATA_10, model = mod)
  model$sample(data = data, seed = k, chains = 1, iter_warmup = 100,
               iter_sampling = 100, refresh = 0, show_messages = FALSE)

f1 <- fit_k(1)
f0 <- fit_k(0)  # created before any fit initializes the methods
tm("init_fit1", f1$init_model_methods())
tm("init_fit_created_before", f0$init_model_methods())
for (k in seq.int(2L, N_FITS)) {
  fk <- fit_k(k)
  tm(sprintf("init_fit%d", k), fk$init_model_methods())
}
tm("init_fit1_again", f1$init_model_methods())

## Each fit keeps its own data: N = 10 and N = 20 give different values.
f20 <- fit_k(20, data = DATA_20)
tm("init_fit_other_data", f20$init_model_methods())
lp10 <- f1$log_prob(0)
lp20 <- f20$log_prob(0)
check("log_prob_data_N10", isTRUE(abs(lp10 - lp_expect(10)) < 1e-10),
      sprintf("%.6f expect %.6f", lp10, lp_expect(10)))
check("log_prob_data_N20", isTRUE(abs(lp20 - lp_expect(20)) < 1e-10),
      sprintf("%.6f expect %.6f", lp20, lp_expect(20)))
lp0 <- f0$log_prob(0)
check("log_prob_fit_created_before", isTRUE(abs(lp0 - lp_expect(10)) < 1e-10),
      sprintf("%.6f", lp0))
## d lp / du at theta = 0.5 is (2 s - N) / 2, s = number of ones:
## N = 10 (s = 2) gives -3, N = 20 (s = 10) gives 0.
g20 <- f20$grad_log_prob(0)
check("grad_log_prob_data_N20", isTRUE(abs(g20 - 0) < 1e-10), sprintf("%.6f", g20))
g10 <- f1$grad_log_prob(0)
check("grad_log_prob_data_N10", isTRUE(abs(g10 + 3) < 1e-10), sprintf("%.6f", g10))

## A new model object of the same program (v10 reuses the executable).
if (MODE == "v10") {
  tm("recreate_model", mod2 <- cmdstan_model(stan))
  fm2 <- fit_k(31, model = mod2)
  tm("init_new_model_object", fm2$init_model_methods())
  check("log_prob_new_model_object", isTRUE(abs(fm2$log_prob(0) - lp_expect(10)) < 1e-10))
}

## saveRDS / readRDS of a fit with initialized methods, then log_prob.
rds <- file.path(work, "fit.rds")
saveRDS(f20, rds)
fr <- readRDS(rds)
lp_r <- NA_real_
tm("log_prob_after_readRDS", lp_r <- tryCatch(fr$log_prob(0), error = function(e) {
  info("readRDS log_prob error: %s", substr(conditionMessage(e), 1, 120))
  NA_real_
}))
check("log_prob_after_readRDS", isTRUE(abs(lp_r - lp_expect(20)) < 1e-10),
      sprintf("%.6f", lp_r))
check("log_prob_original_after_readRDS", isTRUE(abs(f20$log_prob(0) - lp_expect(20)) < 1e-10))

# ── 3. One further init, traced by function ──
FUN_TIMES <- new.env()
trace_fun <- function(fun, ns) {
  t0 <- paste0(".t0_", fun)
  suppressMessages(trace(fun, where = asNamespace(ns), print = FALSE,
    tracer = bquote(assign(.(t0), proc.time()[["elapsed"]], envir = FUN_TIMES)),
    exit = bquote(assign(.(fun), c(get0(.(fun), envir = FUN_TIMES, inherits = FALSE,
                                        ifnotfound = numeric(0)),
                                   proc.time()[["elapsed"]] - get(.(t0), envir = FUN_TIMES)),
                         envir = FUN_TIMES))))
}
## `Rcpp::sourceCpp` is not traced: a trace in the Rcpp namespace records
## no calls. Its time is in the `rest_of_rcpp_source_stan`
## line below. Functions this cmdstanr does not have are skipped.
TRACED <- list(c("expose_model_methods", "cmdstanr"), c("rcpp_source_stan", "cmdstanr"),
               c("check_sundials_fpic", "cmdstanr"), c("get_cmdstan_flags", "cmdstanr"),
               c("cmdstan_make_local", "cmdstanr"), c("initialize_model_pointer", "cmdstanr"))
TRACED <- Filter(function(x) exists(x[[1]], envir = asNamespace(x[[2]]), inherits = FALSE),
                 TRACED)
invisible(lapply(TRACED, function(x) trace_fun(x[[1]], x[[2]])))
ft <- fit_k(98)
tm("init_traced", ft$init_model_methods())
invisible(lapply(TRACED, function(x) suppressMessages(untrace(x[[1]], where = asNamespace(x[[2]])))))
for (x in TRACED) {
  v <- get0(x[[1]], envir = FUN_TIMES, inherits = FALSE, ifnotfound = numeric(0))
  cat(sprintf("FUN %s %s %d %.3f\n", LABEL, x[[1]], length(v), sum(v)))
}
fun_sum <- function(f) sum(get0(f, envir = FUN_TIMES, inherits = FALSE, ifnotfound = 0))
cat(sprintf("FUN %s rest_of_rcpp_source_stan - %.3f\n", LABEL, fun_sum("rcpp_source_stan") -
              fun_sum("get_cmdstan_flags") - fun_sum("cmdstan_make_local")))

# ── 4. One further init, Rprof ──
fp <- fit_k(99)
prof <- file.path(work, "init.prof")
ev <- "event" %in% names(formals(Rprof))
if (ev) Rprof(prof, interval = 0.002, event = "elapsed") else Rprof(prof, interval = 0.002)
tm("init_profiled", fp$init_model_methods())
Rprof(NULL)
info("Rprof event = %s", if (ev) "elapsed" else "default (cpu)")
bt <- tryCatch(summaryRprof(prof)$by.total, error = function(e) NULL)
if (!is.null(bt) && nrow(bt) > 0) {
  rn <- gsub("\"", "", rownames(bt))
  for (i in seq_len(min(30L, nrow(bt))))
    cat(sprintf("PROF %s %s %.3f\n", LABEL, rn[i], bt$total.time[i]))
}
cat(sprintf("DONE %s %d FAIL\n", LABEL, N_FAIL))
