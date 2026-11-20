## test-sweep-user-methods.R --- a user method in a sweep: the `methods`
## argument of `plan_sweep()` and `run_sweep()`, the entries that reach
## the daemons (`runtime$methods`), the sweep-manifest record and the
## resume check.
##
## No CmdStan here: the plans and the dry run fit nothing, and the one
## task that runs uses the stub adapter of `test-worker.R`.
## (`local_methods_file()`, `IS_RAW` and `user_fixture()` are in
## `helper-user-methods.R`.)

# ── Fixtures ───────────────────────────────────────────────────────────

## A user estimator that needs no draws: the fold index is its elpd. It
## runs through `run_task()` on the stub adapter below.
plain_entry <- function(scale = 1)
  method_entry(
    "is_plain",
    estimate = function(ad, spec, full, fold, config, rep_id, sampling, memo) {
      s <- if (is.null(config$scale)) 1 else config$scale
      list(elpd_is_plain = -s * as.integer(fold), mcse_is_plain = 0.25,
           k_is_plain = 0.3)
    },
    columns = c("elpd_is_plain", "mcse_is_plain", "k_is_plain"),
    config = list(scale = scale), flag = "k_is_plain",
    description = "Test estimator: minus the fold index")

## The two adapter members that `run_task()` calls, with no fit.
stub_adapter_min <- function(n_obs = 3L)
  list(
    load_data = function(spec)
      list(data = data.frame(y = seq_len(n_obs), stringsAsFactors = FALSE)),
    fit_full = function(spec, rep_id, sampling, data = NULL)
      structure(list(fit = NULL, model = NULL, standata = list(N = n_obs),
                     draws = NULL, log_lik = NULL,
                     diag = list(init_kind = "random", n_divergent = 0L,
                                 n_max_treedepth = 0L, min_ebfmi = 1.1),
                     meta = list(cell = spec$id, rep_id = as.integer(rep_id),
                                 target = "full", S = 400L, seed = 1L)),
                class = "lb_bundle"),
    n_obs = function(spec, data) n_obs)

# ── 1. The methods argument of a plan ──────────────────────────────────

test_that("plan_sweep takes a methods file, a mixed list, and leaves no state", {
  f <- local_methods_file(IS_RAW)
  my <- read_methods(f)

  pl <- plan_sweep("sleep", methods = my, reps = 2, allow_reduced_reps = TRUE)
  d <- as.data.frame(pl)
  expect_identical(d$cell, "sleep")
  expect_identical(d$methods, "is_raw")
  expect_identical(pl$args$methods, "is_raw")
  expect_identical(names(pl$args$user_methods), "is_raw")
  expect_identical(pl$args$methods_file, normalizePath(f))
  expect_output(print(pl), "is_raw", fixed = TRUE)

  ## A mixed list of an id and an entry, in the given order.
  pl2 <- plan_sweep("sleep", methods = list("psis", my$is_raw), reps = 2,
                    allow_reduced_reps = TRUE)
  expect_identical(pl2$args$methods, c("psis", "is_raw"))
  expect_identical(as.data.frame(pl2)$methods, "psis,is_raw")
  ## One entry alone needs no list, and the entry names its own file.
  pl3 <- plan_sweep("sleep", methods = my$is_raw, reps = 2,
                    allow_reduced_reps = TRUE)
  expect_identical(pl3$args$methods, "is_raw")
  expect_identical(pl3$args$methods_file, normalizePath(f))
  ## An entry that a session built names no methods file.
  pl4 <- plan_sweep("sleep", methods = plain_entry(), reps = 2,
                    allow_reduced_reps = TRUE)
  expect_true(is.na(pl4$args$methods_file))

  ## A character argument gives no entries and no methods file.
  pc <- plan_sweep("sleep", methods = "psis", reps = 2,
                   allow_reduced_reps = TRUE)
  expect_length(pc$args$user_methods, 0L)
  expect_true(is.na(pc$args$methods_file))

  ## The registration ends with the call, also after an error.
  expect_length(.lb_user_methods(), 0L)
  expect_identical(method_ids(), names(METHOD_REGISTRY))
  expect_error(plan_sweep("sleep", methods = list(my$is_raw, "no_such_method"),
                          reps = 2, allow_reduced_reps = TRUE),
               "unknown method id")
  expect_length(.lb_user_methods(), 0L)
  expect_null(.lb_find_method("is_raw"))
})

# ── 2. A config patch of a user method ─────────────────────────────────

test_that("a config patch reaches the config of a user method", {
  e <- plain_entry()
  pl <- plan_sweep("sleep", methods = e, reps = 2, allow_reduced_reps = TRUE,
                   config = "is_plain.scale=2")
  expect_equal(pl$args$config$is_plain$scale, 2)
  expect_identical(lb_config_label(pl$args$config), "is_plain.scale=2")
  ## The worker merges the patch into the entry's own config.
  old <- .lb_push_methods(.lb_methods_arg(e)$entries)
  withr::defer(.lb_pop_methods(old))
  ent <- .lb_task_entries("is_plain", list(config = pl$args$config))
  expect_equal(ent$is_plain$config$scale, 2)
  ## A key the entry does not declare stops the call.
  expect_error(plan_sweep("sleep", methods = e, reps = 2,
                          allow_reduced_reps = TRUE,
                          config = "is_plain.nope=2"),
               "has no config key")
})

# ── 3. The entry runs after serialization, in a fresh process ──────────

test_that("the estimate function of a methods file runs in a fresh R process", {
  ## The child process loads the package source with
  ## `devtools::load_all()`, as a daemon does. The guards below skip the
  ## test where the source tree or devtools is missing, for example on
  ## CRAN.
  skip_if_not_installed("devtools")
  rscript <- file.path(R.home("bin"), "Rscript")
  skip_if_not(file.exists(rscript), "Rscript not found")
  pkg <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
  skip_if_not(file.exists(file.path(pkg, "DESCRIPTION")),
              "package source not found")

  e <- read_methods(local_methods_file(IS_RAW))$is_raw
  ## The environment of the estimator is the environment of the methods
  ## file, whose parent is `baseenv()`, so the entry carries nothing
  ## else of the reading session.
  expect_identical(parent.env(environment(e$estimate)), baseenv())
  ## The sweep sends the entry to every daemon, so it must stay small.
  ## The shared helpers in that environment carry no source reference
  ## (`removeSource()`), which would add the text of their whole file.
  expect_lt(length(serialize(e, NULL)), 100000L)

  fx <- user_fixture()
  spec <- resolve_model("sleep")
  want <- e$estimate(fx$ad, spec, fx$bundle, 2L, list(), 1L,
                     list(chains = 4L), memo_new())

  d <- withr::local_tempdir()
  inp <- file.path(d, "entry.rds")
  saveRDS(list(entry = e, ad = fx$ad, bundle = fx$bundle, spec = spec), inp)
  sf <- file.path(d, "run_entry.R")
  writeLines(c(
    'a <- commandArgs(trailingOnly = TRUE)',
    'devtools::load_all(a[[1L]], quiet = TRUE)',
    'x <- readRDS(a[[2L]])',
    'ns <- asNamespace("loobench")',
    'get(".lb_push_methods", envir = ns)(list(is_raw = x$entry))',
    'e <- get(".lb_find_method", envir = ns)("is_raw")',
    'out <- e$estimate(x$ad, x$spec, x$bundle, 2L, list(), 1L,',
    '                  list(chains = 4L), memo_new())',
    'cat(sprintf("md5=%s\\n", get(".lb_method_md5", envir = ns)(e)))',
    'cat(sprintf("elpd=%.12f k=%.12f\\n", out$elpd_is_raw, out$k_is_raw))'), sf)
  out <- suppressWarnings(system2(rscript, c(shQuote(sf), shQuote(pkg),
                                             shQuote(inp)),
                                  stdout = TRUE, stderr = TRUE, timeout = 300))
  log <- paste(out, collapse = "\n")
  line <- grep("^elpd=", out, value = TRUE)
  if (length(line) != 1L) {
    fail(paste("the child process printed no result:", log))
    return(invisible())
  }
  got <- as.numeric(strsplit(sub("^elpd=", "", line), " k=")[[1L]])
  expect_equal(got[[1L]], want$elpd_is_raw)
  expect_equal(got[[2L]], want$k_is_raw)
  ## The digest of the entry is the same in the child process, so the
  ## manifest record of a master and the entry on a daemon agree.
  expect_identical(sub("^md5=", "", grep("^md5=", out, value = TRUE)),
                   .lb_method_md5(e))
})

# ── 4. The sweep manifest and the resume check ─────────────────────────

test_that("the sweep manifest records the definition of each user method", {
  f <- local_methods_file(IS_RAW)
  my <- read_methods(f)
  root <- withr::local_tempdir()
  ## The whole `read_methods()` result: its attribute `file` is the
  ## methods file of the record. A list built by hand has no such
  ## attribute, and then the `methods_file` attribute of each entry
  ## names the file. Only an entry that a session builds has no file.
  capture.output(res <- run_sweep("sleep", methods = my, reps = 2,
                                  allow_reduced_reps = TRUE,
                                  site = "local", root = root, dry_run = TRUE))
  expect_identical(res$status, "dry run")
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(names(m$user_methods), "is_raw")
  rec <- m$user_methods$is_raw
  expect_identical(rec$id, "is_raw")
  expect_identical(rec$columns, c("elpd_is_raw", "mcse_is_raw", "k_is_raw"))
  expect_identical(rec$needs, "log_lik")
  expect_identical(rec$cost, "fast")
  expect_identical(rec$file, normalizePath(f))
  expect_identical(rec$estimate_md5, .lb_method_md5(my$is_raw))
  ## A sweep of built-in methods writes the same fields, and
  ## `user_methods` is null there, as `user_cell` is null for a built-in
  ## cell.
  capture.output(res2 <- run_sweep("sleep", methods = "psis", reps = 2,
                                   allow_reduced_reps = TRUE, site = "local",
                                   root = root, dry_run = TRUE))
  m2 <- jsonlite::read_json(file.path(res2$cells$dir, "_sweep_manifest.json"))
  expect_null(m2$user_methods)
  expect_null(m2$user_cell)
  expect_identical(names(m2), names(m))
})

test_that(".lb_method_md5 is a digest of the estimator text alone", {
  f <- local_methods_file(IS_RAW)
  ## The same file read twice, and the same file read with and without
  ## source references: one digest. A daemon and its master therefore
  ## agree, whatever their `keep.source` option is.
  expect_identical(.lb_method_md5(read_methods(f)$is_raw),
                   .lb_method_md5(read_methods(f)$is_raw))
  with_src <- withr::with_options(list(keep.source = TRUE),
                                  read_methods(f)$is_raw)
  without <- withr::with_options(list(keep.source = FALSE),
                                 read_methods(f)$is_raw)
  expect_identical(.lb_method_md5(with_src), .lb_method_md5(without))
  ## An entry built in a session, not read from a file: the same rule.
  entry_src <- function(keep)
    eval(parse(text = paste(c('function(ad, spec, full, fold, config, rep_id,',
                              '         sampling, memo) {',
                              '  ## a comment of the author',
                              '  list(elpd_x = 1, mcse_x = 2)',
                              '}'), collapse = "\n"), keep.source = keep))
  e_true <- method_entry("x", estimate = entry_src(TRUE),
                         columns = c("elpd_x", "mcse_x"))
  e_false <- method_entry("x", estimate = entry_src(FALSE),
                          columns = c("elpd_x", "mcse_x"))
  expect_identical(.lb_method_md5(e_true), .lb_method_md5(e_false))
  ## One character of the estimator body gives another digest.
  one_char <- sub("-m - log(mean(exp(-ll - m)))", "-m - log(mean(exp(-ll + m)))",
                  IS_RAW, fixed = TRUE)
  expect_false(identical(one_char, IS_RAW))
  expect_false(identical(.lb_method_md5(read_methods(f)$is_raw),
                         .lb_method_md5(read_methods(
                           local_methods_file(one_char))$is_raw)))
  ## Another argument list also gives another digest; an entry without
  ## an estimator gives NA.
  e_arg <- e_false
  e_arg$estimate <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo, extra = 1) list(elpd_x = 1, mcse_x = 2)
  expect_false(identical(.lb_method_md5(e_false), .lb_method_md5(e_arg)))
  expect_identical(.lb_method_md5(list()), NA_character_)
})

test_that("the digest of an estimator covers the helpers and constants of its file", {
  base <- c(
    'K <- 2',
    'helper <- function(ll) max(-ll)',
    'est <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {',
    '  ll <- fold_log_lik(ad, spec, full, fold, memo)',
    '  m <- helper(ll)',
    '  list(elpd_h = (-m - log(mean(exp(-ll - m)))) / K, mcse_h = 0)',
    '}',
    'methods <- list(method_entry("h", estimate = est,',
    '  columns = c("elpd_h", "mcse_h")))')
  md5 <- function(lines) .lb_method_md5(read_methods(local_methods_file(lines))$h)
  m0 <- md5(base)
  ## One file, two reads: one digest. The master and its daemons agree.
  expect_identical(m0, md5(base))
  ## A helper body and a constant of the file change the numbers, so
  ## they change the digest.
  expect_false(identical(m0, md5(sub("max(-ll)", "max(-ll) + 1", base,
                                     fixed = TRUE))))
  expect_false(identical(m0, md5(sub("K <- 2", "K <- 3", base, fixed = TRUE))))
  ## Any other object of the file is part of the definition.
  expect_false(identical(m0, md5(c("OTHER <- 1", base))))
  ## A comment and the layout are not.
  expect_identical(m0, md5(c("## a comment of the author", base)))
  expect_identical(m0, md5(sub("K <- 2", "K  <-  2", base, fixed = TRUE)))
})

test_that("the manifest record names the methods file of a subset of a read", {
  f <- local_methods_file(IS_RAW)
  my <- read_methods(f)
  ## A subset of the read, and a list of an id and an entry: the list
  ## has no `file` attribute, so the attribute of the entry gives the
  ## path.
  for (m in list(my["is_raw"], c(list("psis"), my))) {
    rec <- lb_sweep_user_methods(m, c("psis", "is_raw"))
    expect_identical(names(rec), "is_raw")
    expect_identical(rec$is_raw$file, normalizePath(f))
  }
  ## The same path through `run_sweep()`: the manifest of the sweep.
  root <- withr::local_tempdir()
  capture.output(res <- run_sweep("sleep", methods = my["is_raw"], reps = 2,
                                  allow_reduced_reps = TRUE, site = "local",
                                  root = root, dry_run = TRUE))
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(m$user_methods$is_raw$file, normalizePath(f))
  expect_identical(m$selection$methods, "is_raw")
  ## An entry that a session built records no file.
  rec2 <- lb_sweep_user_methods(list(is_plain = plain_entry()), "is_plain")
  expect_null(rec2$is_plain$file)
})

test_that("the manifest records mcse_total and does not compare it", {
  cols <- c("elpd_tot", "mcse_tot", "mcse_tot_total")
  est <- function(ad, spec, full, fold, config, rep_id, sampling, memo)
    list(elpd_tot = 0, mcse_tot = 0, mcse_tot_total = 0)
  with_tot <- method_entry("tot", estimate = est, columns = cols,
                           mcse_total = "mcse_tot_total")
  without <- method_entry("tot", estimate = est, columns = cols)
  rec <- lb_sweep_user_methods(list(tot = with_tot), "tot")
  expect_identical(rec$tot$mcse_total, "mcse_tot_total")
  expect_identical(
    lb_sweep_user_methods(list(tot = without), "tot")$tot$mcse_total,
    NA_character_)

  d <- withr::local_tempdir()
  writeLines("x", file.path(d, "sleep_rep001.rds"))
  write_sweep_manifest(d, list(cells = "sleep", methods = "tot", S = 400L,
                               reps = 1L, root = d, site = "local",
                               user_methods = rec))
  m <- jsonlite::read_json(file.path(d, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(m$user_methods$tot$mcse_total, "mcse_tot_total")
  ## The field changes the audit and not the stored values, so a resume
  ## that drops it is not a conflict.
  expect_null(lb_user_method_conflict(d, "sleep", "tot",
                                      list(tot = without))$error)
  ## An estimator with another body still stops the resume.
  other <- with_tot
  other$estimate <- function(ad, spec, full, fold, config, rep_id, sampling,
                             memo)
    list(elpd_tot = 1, mcse_tot = 0, mcse_tot_total = 0)
  expect_match(lb_user_method_conflict(d, "sleep", "tot",
                                       list(tot = other))$error,
               "estimate_md5")
})

test_that("a derived audit row registers, selects nothing and is recorded", {
  f <- local_methods_file(IS_RAW_PSIS)
  my <- read_methods(f)
  a <- .lb_methods_arg(my)
  ## The estimator is selected; the derived row is registered only.
  expect_identical(a$ids, "is_raw")
  expect_identical(names(a$entries), c("is_raw", "is_raw_psis"))

  pl <- plan_sweep("sleep", methods = my, reps = 2, allow_reduced_reps = TRUE)
  expect_identical(pl$args$methods, "is_raw")
  expect_identical(as.data.frame(pl)$methods, "is_raw")
  ## The id of a derived row as a string stops the call.
  expect_error(plan_sweep("sleep", methods = c(list("is_raw_psis"), my),
                          reps = 2, allow_reduced_reps = TRUE),
               "derived audit row")
  expect_null(.lb_find_method("is_raw_psis"))

  root <- withr::local_tempdir()
  capture.output(res <- run_sweep("sleep", methods = my, reps = 2,
                                  allow_reduced_reps = TRUE, site = "local",
                                  root = root, dry_run = TRUE))
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(names(m$user_methods), c("is_raw", "is_raw_psis"))
  expect_identical(m$selection$methods, "is_raw")
  rec <- m$user_methods$is_raw_psis
  expect_identical(rec$kind, "derived")
  expect_identical(rec$components, "is_raw")
  expect_identical(rec$columns, c("elpd_is_raw_psis", "mcse_is_raw_psis"))
  ## A derived row has no estimator, so it has no digest.
  expect_null(rec$estimate_md5)
  expect_identical(m$user_methods$is_raw$kind, "estimator")
  expect_identical(m$user_methods$is_raw$estimate_md5,
                   .lb_method_md5(my$is_raw))
  ## A cell that does not run the component records neither.
  expect_null(lb_sweep_user_methods(my, "psis"))
  expect_identical(names(lb_sweep_user_methods(my, "is_raw")),
                   c("is_raw", "is_raw_psis"))
})

test_that("the task runtime ships a derived audit row and no daemon runs it", {
  my <- read_methods(local_methods_file(IS_RAW_PSIS))
  root <- withr::local_tempdir()
  seen <- NULL
  testthat::local_mocked_bindings(
    build_tasks = function(..., runtime = list()) {
      seen <<- runtime
      .lb_empty_tasks()
    })
  capture.output(run_sweep("sleep", methods = my, reps = 2,
                           allow_reduced_reps = TRUE, site = "local",
                           root = root, dry_run = TRUE))
  expect_identical(names(seen$methods), c("is_raw", "is_raw_psis"))
  expect_identical(seen$methods$is_raw_psis$kind, "derived")

  ## A daemon registers the whole set and runs the method ids of its
  ## task, which are estimators.
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  testthat::local_mocked_bindings(
    run_task = function(spec, methods, ...)
      list(methods = methods, registered = sort(names(.lb_user_methods()))))
  task <- list(cell = "sleep", methods = "is_raw", rep_id = 1L,
               fold_set = 1L, out_dir = tempdir())
  got <- run_task_on_daemon(task, pkg_dir = ".",
                            runtime = list(S = 400L, methods = my))
  expect_identical(got$methods, "is_raw")
  expect_identical(got$registered, c("is_raw", "is_raw_psis"))
})

test_that("a resume compares the estimators and not the derived rows", {
  my <- read_methods(local_methods_file(IS_RAW_PSIS))
  d <- withr::local_tempdir()
  writeLines("x", file.path(d, "sleep_rep001.rds"))
  manifest <- function(um)
    write_sweep_manifest(d, list(cells = "sleep", methods = "is_raw",
                                 S = 400L, reps = 1L, root = d,
                                 site = "local",
                                 user_methods = lb_sweep_user_methods(um,
                                                                      "is_raw")))
  manifest(my)
  ## The columns of the derived row are columns of its component, so
  ## they are no clash and no unknown definition.
  chk <- lb_user_method_conflict(d, "sleep", "is_raw", my)
  expect_null(chk$error)
  expect_null(chk$info)
  ## The estimator alone resumes the same directory.
  expect_null(lb_user_method_conflict(d, "sleep", "is_raw", my["is_raw"])$error)
  ## A manifest written without the derived row: adding the row later
  ## changes no stored value, so the resume continues.
  manifest(my["is_raw"])
  later <- lb_user_method_conflict(d, "sleep", "is_raw", my)
  expect_null(later$error)
  expect_null(later$info)
  ## Another estimator under the same id still stops the resume.
  other <- my
  other$is_raw$estimate <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo) list()
  expect_match(lb_user_method_conflict(d, "sleep", "is_raw", other)$error,
               "another definition of method is_raw")
})

test_that("a resume with another definition of a user method stops", {
  my <- read_methods(local_methods_file(IS_RAW))
  manifest <- function(dir, recs) {
    writeLines("x", file.path(dir, "sleep_rep001.rds"))
    write_sweep_manifest(dir, c(list(cells = "sleep", methods = "is_raw",
                                     S = 400L, reps = 1L, root = dir,
                                     site = "local"), recs))
  }
  d <- withr::local_tempdir()
  manifest(d, list(user_methods = lb_sweep_user_methods(my, "is_raw")))

  ## The same definition resumes.
  same <- lb_user_method_conflict(d, "sleep", "is_raw", my)
  expect_null(same$error)
  expect_null(same$warning)
  ## A cell that runs built-in methods only is never refused.
  expect_null(lb_user_method_conflict(d, "sleep", "psis", list())$error)

  ## Another estimator under the same id.
  other <- my
  other$is_raw$estimate <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo) list()
  err <- lb_user_method_conflict(d, "sleep", "is_raw", other)$error
  expect_match(err, "is_raw (estimate_md5)", fixed = TRUE)
  expect_match(err, "use another tag", fixed = TRUE)
  ## Other columns, another configuration, other intermediates.
  for (fld in c("columns", "config", "needs")) {
    alt <- my
    alt$is_raw[[fld]] <- switch(fld,
      columns = c("elpd_is_raw", "mcse_is_raw"),
      config = list(scale = 2),
      needs = character(0))
    expect_match(lb_user_method_conflict(d, "sleep", "is_raw", alt)$error,
                 sprintf("is_raw (%s)", fld), fixed = TRUE, info = fld)
  }
  ## An integer and a double of the same config value are one definition.
  num <- my
  num$is_raw$config <- list(scale = 2L)
  d_num <- withr::local_tempdir()
  manifest(d_num, list(user_methods = lb_sweep_user_methods(num, "is_raw")))
  num$is_raw$config <- list(scale = 2)
  expect_null(lb_user_method_conflict(d_num, "sleep", "is_raw", num)$error)

  ## A sweep directory without output, and a manifest of a sweep that
  ## records no user method.
  d_empty <- withr::local_tempdir()
  expect_null(lb_user_method_conflict(d_empty, "sleep", "is_raw", my)$error)
  ## A manifest that records no user method, and output that carries no
  ## column of the method: the launch adds the method and continues.
  d_old <- withr::local_tempdir()
  manifest(d_old, list())
  old_chk <- lb_user_method_conflict(d_old, "sleep", "is_raw", my)
  expect_null(old_chk$error)
  expect_match(old_chk$info, "holds no output of method is_raw", fixed = TRUE)
})

test_that("an unrecorded method whose column the output holds stops the resume", {
  my <- read_methods(local_methods_file(IS_RAW))
  rep_frame <- function(cols)
    as.data.frame(c(list(cell = "sleep", rep_id = 1L, fold = 1L, S = 400L),
                    stats::setNames(as.list(rep(0, length(cols))), cols)),
                  stringsAsFactors = FALSE)
  arm <- function(cols, recs = list()) {
    d <- new_tempdir()
    saveRDS(rep_frame(cols), file.path(d, "sleep_rep001.rds"))
    write_sweep_manifest(d, c(list(cells = "sleep", methods = "is_raw",
                                   S = 400L, reps = 1L, root = d,
                                   site = "local"), recs))
    d
  }
  ## The output of an unknown definition: the manifest records nothing
  ## and the per-rep file carries the elpd column of the id.
  d <- arm(c("elpd_is_raw", "mcse_is_raw", "k_is_raw"))
  chk <- lb_user_method_conflict(d, "sleep", "is_raw", my)
  expect_match(chk$error, "elpd_is_raw", fixed = TRUE)
  expect_match(chk$error, "records no definition of method is_raw",
               fixed = TRUE)
  expect_match(chk$error, "use another tag", fixed = TRUE)
  expect_null(chk$info)

  ## A method added to a directory that holds no output of it: no error,
  ## one info line.
  d2 <- arm(c("elpd_psis", "mcse_psis", "k_psis"))
  chk2 <- lb_user_method_conflict(d2, "sleep", c("psis", "is_raw"), my)
  expect_null(chk2$error)
  expect_match(chk2$info, "holds no output of method is_raw", fixed = TRUE)

  ## The check reads the fold checkpoints of a rep when the directory
  ## holds no per-rep file.
  d3 <- withr::local_tempdir()
  p <- fold_ckpt_path(d3, resolve_model("sleep"), 1L, 1L)
  dir.create(dirname(p), recursive = TRUE)
  saveRDS(rep_frame(c("elpd_is_raw", "mcse_is_raw")), p)
  write_sweep_manifest(d3, list(cells = "sleep", methods = "is_raw", S = 400L,
                                reps = 1L, root = d3, site = "local"))
  expect_match(lb_user_method_conflict(d3, "sleep", "is_raw", my)$error,
               "use another tag", fixed = TRUE)
})

test_that("a column that another method of the directory writes stops the resume", {
  my <- read_methods(local_methods_file(IS_RAW))
  ## The id `is` passes the column rules and declares `elpd_is_raw`, the
  ## column of the method `is_raw`.
  is_e <- method_entry(
    "is", columns = c("elpd_is", "mcse_is", "elpd_is_raw"),
    estimate = function(ad, spec, full, fold, config, rep_id, sampling, memo)
      list(elpd_is = 0, mcse_is = 0, elpd_is_raw = 0))
  d <- withr::local_tempdir()
  writeLines("x", file.path(d, "sleep_rep001.rds"))
  write_sweep_manifest(d, list(cells = "sleep", methods = "is_raw", S = 400L,
                               reps = 1L, root = d, site = "local",
                               user_methods = lb_sweep_user_methods(my, "is_raw")))
  err <- lb_user_method_conflict(d, "sleep", "is", list(is = is_e))$error
  expect_match(err, "elpd_is_raw", fixed = TRUE)
  expect_match(err, "under another method id", fixed = TRUE)
  expect_match(err, "use another tag", fixed = TRUE)
  ## A column of a built-in method is refused the same way.
  bi <- method_entry(
    "psis_x", columns = c("elpd_psis_x", "mcse_psis_x"),
    estimate = function(ad, spec, full, fold, config, rep_id, sampling, memo)
      list(elpd_psis_x = 0, mcse_psis_x = 0))
  bi$columns <- c("elpd_psis_x", "mcse_psis_x", "elpd_psis")
  expect_match(lb_user_method_conflict(d, "sleep", "psis_x",
                                       list(psis_x = bi))$error,
               "a built-in method", fixed = TRUE)
  ## In one call the column rule already refuses the two ids.
  expect_error(.lb_check_user_methods(list(is_e, my$is_raw), "methods"),
               "elpd_is_raw are also columns of another method", fixed = TRUE)
})

test_that("a nested config of a user method is one definition after a round trip", {
  e <- method_entry(
    "u_cfg", columns = c("elpd_u_cfg", "mcse_u_cfg"),
    config = list(a = 1, b = c(1, 2), c = list(d = "x")),
    estimate = function(ad, spec, full, fold, config, rep_id, sampling, memo)
      list(elpd_u_cfg = 0, mcse_u_cfg = 0))
  um <- list(u_cfg = e)
  d <- withr::local_tempdir()
  writeLines("x", file.path(d, "sleep_rep001.rds"))
  write_sweep_manifest(d, list(cells = "sleep", methods = "u_cfg", S = 400L,
                               reps = 1L, root = d, site = "local",
                               user_methods = lb_sweep_user_methods(um, "u_cfg")))
  ## The same definition resumes: the comparison reads both sides
  ## through the shape that `jsonlite` returns.
  chk <- lb_user_method_conflict(d, "sleep", "u_cfg", um)
  expect_null(chk$error)
  expect_null(chk$info)
  ## Another value inside the nested list is another definition.
  alt <- um
  alt$u_cfg$config$c$d <- "y"
  expect_match(lb_user_method_conflict(d, "sleep", "u_cfg", alt)$error,
               "u_cfg (config)", fixed = TRUE)
})

test_that("run_sweep stops on a resume with another user method definition", {
  my <- read_methods(local_methods_file(IS_RAW))
  root <- withr::local_tempdir()
  d <- resume_dir_for(resolve_model("sleep"), 400L, "um", root = root)
  dir.create(d, recursive = TRUE)
  writeLines("x", file.path(d, "sleep_rep001.rds"))
  ## The sampler record of the launch, so the user-method check is the
  ## first one that fires (`sleep` runs at 18 significant digits).
  write_sweep_manifest(d, list(cells = "sleep", methods = "is_raw", S = 400L,
                               reps = 1L, root = root, site = "local",
                               sampler = sampling_for("sleep", 400L),
                               user_methods = lb_sweep_user_methods(my, "is_raw")))
  other <- my
  other$is_raw$estimate <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo) list()
  expect_error(
    capture.output(run_sweep("sleep", methods = other$is_raw, smoke = TRUE,
                             tag = "um", root = root, site = "local",
                             dry_run = TRUE)),
    "another definition of a user method")
})

test_that("the task runtime of a sweep carries the user method entries", {
  my <- read_methods(local_methods_file(IS_RAW))
  root <- withr::local_tempdir()
  seen <- NULL
  ## `build_tasks()` gets the runtime that every daemon receives
  ## (`runtime_common`, R/sweep_run.R). The stub returns no task, so
  ## the dry run dispatches nothing.
  testthat::local_mocked_bindings(
    build_tasks = function(..., runtime = list()) {
      seen <<- runtime
      .lb_empty_tasks()
    })
  capture.output(run_sweep("sleep", methods = list("psis", my$is_raw),
                           reps = 2, allow_reduced_reps = TRUE,
                           site = "local", root = root, dry_run = TRUE))
  expect_identical(names(seen$methods), "is_raw")
  expect_identical(seen$methods$is_raw$columns, my$is_raw$columns)
  expect_true(is.function(seen$methods$is_raw$estimate))
  ## This argument does not change the cells of the same runtime.
  expect_identical(seen$cells, list())
  ## A sweep of built-in methods sends an empty method set.
  capture.output(run_sweep("sleep", methods = "psis", reps = 2,
                           allow_reduced_reps = TRUE, site = "local",
                           root = root, dry_run = TRUE))
  expect_identical(seen$methods, list())
})

# ── 5. The daemon side and one task end to end ─────────────────────────

test_that("a daemon registers the user methods of its task runtime", {
  e <- plain_entry()
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  testthat::local_mocked_bindings(
    run_task = function(spec, methods, ...) .lb_find_method(methods)$description)
  task <- list(cell = "sleep", methods = "is_plain", rep_id = 1L,
               fold_set = 1L, out_dir = tempdir())
  got <- run_task_on_daemon(task, pkg_dir = ".",
                            runtime = list(S = 400L,
                                           methods = list(is_plain = e)))
  attr(got, "worker_task_wall_sec") <- NULL
  expect_identical(got, e$description)
})

test_that("a task of a user method writes its columns through run_task_on_daemon", {
  e <- plain_entry()
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  task <- list(cell = "sleep", methods = c("psis", "is_plain"), rep_id = 1L,
               fold_set = 1:3, out_dir = d, n_folds = 3L)
  res <- NULL
  utils::capture.output(res <- run_task_on_daemon(
    task, pkg_dir = ".",
    runtime = list(S = 400L, methods = list(is_plain = e),
                   adapter = stub_adapter_min(),
                   estimators = list(psis = function(ad, spec, full, fold,
                                                     config, rep_id, sampling,
                                                     memo)
                     list(elpd_psis = -1, mcse_psis = 0.1,
                          mcse_psis_loopkg = 0.11, k_psis = 0.2,
                          mcse_psis_ij = NA_real_,
                          bias_jensen_truncgpd_psis = NA_real_)),
                   config = list(is_plain = list(scale = 3)))))
  expect_identical(res$folds_done, 1:3)
  expect_length(res$errors, 0L)
  df <- readRDS(fold_ckpt_path(d, spec, 1L, 2L))
  expect_true(all(c("elpd_is_plain", "mcse_is_plain", "k_is_plain") %in%
                    names(df)))
  expect_identical(names(df), schema_for(c("psis", "is_plain")))
  ## The `--config` patch reaches the estimator on the daemon side.
  expect_equal(df$elpd_is_plain, -6)
  expect_true(is.finite(df$elpd_is_plain))
  expect_equal(df$k_is_plain, 0.3)
  ## The per-rep file of the rep holds the columns of the user method,
  ## in the column set of the two methods.
  utils::capture.output(
    p <- assemble_per_rep(d, spec, 1L, 3L,
                          columns = schema_for(c("psis", "is_plain"))))
  pr <- readRDS(p)
  expect_identical(nrow(pr), 3L)
  expect_identical(names(pr), schema_for(c("psis", "is_plain")))
  expect_equal(pr$elpd_is_plain, c(-3, -6, -9))
  expect_equal(pr$elpd_psis, rep(-1, 3))
})

test_that("two tasks of one daemon run the same user method", {
  e <- plain_entry()
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  ## Every task carries its own copy of the runtime: a daemon
  ## deserializes it once per task, so the entry of the second task is a
  ## copy of the entry that the first task registered.
  runtime <- function()
    unserialize(serialize(list(S = 400L, methods = list(is_plain = e),
                               adapter = stub_adapter_min()), NULL))
  run_one <- function(rep_id) {
    res <- NULL
    utils::capture.output(res <- run_task_on_daemon(
      list(cell = "sleep", methods = "is_plain", rep_id = rep_id,
           fold_set = 1:3, out_dir = d, n_folds = 3L),
      pkg_dir = ".", runtime = runtime()))
    res
  }
  expect_identical(run_one(1L)$folds_done, 1:3)
  r2 <- run_one(2L)
  expect_identical(r2$folds_done, 1:3)
  expect_length(r2$errors, 0L)
  expect_equal(readRDS(fold_ckpt_path(d, spec, 2L, 2L))$elpd_is_plain, -2)
})

test_that("a user estimator that returns other names fails its fold", {
  bad <- method_entry(
    "is_bad", columns = c("elpd_is_bad", "mcse_is_bad"),
    estimate = function(ad, spec, full, fold, config, rep_id, sampling, memo)
      list(elpd_is_bad = -1, mcse_is_bad_typo = 0.25))
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  d <- new_tempdir()
  err <- tryCatch(utils::capture.output(run_task_on_daemon(
    list(cell = "sleep", methods = "is_bad", rep_id = 1L, fold_set = 1:2,
         out_dir = d, n_folds = 2L),
    pkg_dir = ".",
    runtime = list(S = 400L, methods = list(is_bad = bad),
                   adapter = stub_adapter_min(n_obs = 2L)))),
    error = function(e) e)
  expect_s3_class(err, "lb_task_error")
  expect_length(err$folds_done, 0L)
  expect_length(err$errors, 2L)
  msg <- vapply(err$errors, function(x) x$message, character(1))
  ## The message names the method, the names it returns and the
  ## contract.
  expect_true(all(grepl("method is_bad returned", msg, fixed = TRUE)))
  expect_true(all(grepl("mcse_is_bad_typo", msg, fixed = TRUE)))
  expect_true(all(grepl("elpd_is_bad, mcse_is_bad", msg, fixed = TRUE)))
  ## The task writes no fold checkpoint for a fold whose method fails.
  expect_false(file.exists(fold_ckpt_path(d, resolve_model("sleep"), 1L, 1L)))
})
