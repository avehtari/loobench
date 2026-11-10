## test-read-methods.R --- the methods file (`read_methods()`), the
## rules of a user method, the `methods` argument, the `flag` field and
## the two exported fold helpers.
##
## `local_methods_file()`, `IS_RAW` and `user_fixture()` are in
## `helper-user-methods.R`.

# ── Fixtures ───────────────────────────────────────────────────────────

## `method_entry()` code for a user estimator, with `extra` appended to
## the argument list.
entry_code <- function(id, extra = "") sprintf(paste0(
  'method_entry("%s", estimate = function(...) list(), ',
  'columns = c("elpd_%s", "mcse_%s")%s)'), id, id, id, extra)

# ── The user family and the flag field of method_entry() ───────────────

test_that("METHOD_FAMILIES has the user family and method_entry() defaults to it", {
  expect_true("user" %in% METHOD_FAMILIES)
  e <- method_entry("u1", estimate = function(...) list(),
                    columns = c("elpd_u1", "mcse_u1"))
  expect_identical(e$family, "user")
  ## Every built-in entry names its family.
  fam <- vapply(METHOD_REGISTRY, function(x) x$family, character(1))
  expect_false(any(fam == "user"))
  expect_true(all(fam %in% METHOD_FAMILIES))
})

test_that("method_entry() takes a flag column, a flag function or NULL", {
  mk <- function(...) method_entry(
    "u1", estimate = function(...) list(),
    columns = c("elpd_u1", "mcse_u1", "k_u1"), ...)
  expect_null(mk()$flag)
  expect_identical(mk(flag = "k_u1")$flag, "k_u1")
  fn <- function(df) list(fired = rep(FALSE, nrow(df)),
                          keep = rep(TRUE, nrow(df)), rule = "k_u1 > 0.7")
  expect_identical(mk(flag = fn)$flag, fn)
  expect_error(mk(flag = "k_other"), "is not in `columns`", fixed = TRUE)
  expect_error(mk(flag = 1), "must be NULL, one name of `columns`", fixed = TRUE)
  expect_error(mk(flag = c("k_u1", "elpd_u1")), "must be NULL, one name of")
  expect_error(mk(flag = NA_character_), "must be NULL, one name of")
  ## A built-in entry sets no flag; the audit has its own rule per id.
  expect_null(METHOD_REGISTRY$psis$flag)
})

test_that("method_entry() takes a mcse_total column or NULL", {
  mk <- function(...) method_entry(
    "u1", estimate = function(...) list(),
    columns = c("elpd_u1", "mcse_u1", "mcse_u1_total"), ...)
  expect_null(mk()$mcse_total)
  expect_identical(mk(mcse_total = "mcse_u1_total")$mcse_total,
                   "mcse_u1_total")
  ## A column of another method, or no column at all, is refused, and
  ## the message names the method id.
  expect_error(mk(mcse_total = "mcse_psis_ij"),
               "method_entry(u1): `mcse_total` column mcse_psis_ij is not in",
               fixed = TRUE)
  expect_error(mk(mcse_total = "mcse_u1_gone"), "is not in `columns`",
               fixed = TRUE)
  for (bad in list(NA_character_, c("elpd_u1", "mcse_u1"), 1, ""))
    expect_error(mk(mcse_total = bad),
                 if (identical(bad, "")) "is not in `columns`"
                 else "must be NULL or one name of `columns`", fixed = TRUE)
  ## No built-in entry sets the field: the audit knows the cell-total
  ## column of every built-in method.
  expect_true(all(vapply(METHOD_REGISTRY,
                         function(e) is.null(e$mcse_total), logical(1))))
  ## A methods file can name the column, and the column rules accept it.
  f <- local_methods_file(c(
    'methods <- list(method_entry("u_tot", estimate = function(...) list(),',
    '  columns = c("elpd_u_tot", "mcse_u_tot", "mcse_u_tot_total"),',
    '  mcse_total = "mcse_u_tot_total"))'))
  expect_identical(read_methods(f)$u_tot$mcse_total, "mcse_u_tot_total")
})

# ── The two exported fold helpers ──────────────────────────────────────

test_that("fold_log_lik() and fold_n_chains() are the shared fold helpers", {
  fx <- user_fixture()
  spec <- resolve_model("sleep")
  ll <- fold_log_lik(fx$ad, spec, fx$bundle, 2L, memo_new())
  expect_identical(
    ll, .lb_fold_log_lik(fx$ad, spec, fx$bundle, 2L, memo_new())$log_lik)
  expect_length(ll, nrow(fx$ll))
  expect_equal(as.numeric(ll), as.numeric(fx$ll[, 2L]))
  ## `memo = NULL` is the default: no cache, same vector.
  expect_identical(fold_log_lik(fx$ad, spec, fx$bundle, 2L), ll)

  expect_identical(fold_n_chains(list(chains = 4L)), 4L)
  expect_identical(fold_n_chains(list(chains = 4L), fx$bundle),
                   .lb_n_chains(list(chains = 4L), fx$bundle))
  expect_identical(fold_n_chains(), 1L)
})

# ── A valid methods file ───────────────────────────────────────────────

test_that("read_methods() returns the entries of a valid file", {
  f <- local_methods_file(IS_RAW)
  n0 <- length(METHOD_REGISTRY)
  my <- read_methods(f)
  expect_identical(names(my), "is_raw")
  expect_identical(attr(my, "file"), normalizePath(f))
  e <- my$is_raw
  expect_s3_class(e, "loobench_method")
  expect_identical(e$id, "is_raw")
  expect_identical(e$kind, "estimator")
  expect_identical(e$family, "user")
  expect_identical(e$columns, c("elpd_is_raw", "mcse_is_raw", "k_is_raw"))
  expect_identical(e$needs, "log_lik")
  expect_identical(e$flag, "k_is_raw")
  ## A user method runs when the caller names its id.
  expect_false(e$headline)
  ## No session state: reading a file does not make its ids known.
  expect_null(.lb_find_method("is_raw"))
  expect_identical(method_ids(), names(METHOD_REGISTRY))
  expect_length(METHOD_REGISTRY, n0)
})

test_that("the estimator of a methods file runs on a synthetic bundle", {
  e <- read_methods(local_methods_file(IS_RAW))$is_raw
  fx <- user_fixture()
  out <- e$estimate(fx$ad, resolve_model("sleep"), fx$bundle, 2L, list(), 1L,
                    list(chains = 4L), memo_new())
  expect_identical(names(out), e$columns)
  expect_true(all(vapply(out, function(v) is.numeric(v) && length(v) == 1L,
                         logical(1))))
  ll <- as.numeric(fx$ll[, 2L])
  m <- max(-ll)
  expect_equal(out$elpd_is_raw, -m - log(mean(exp(-ll - m))))
  d <- psis_elpd_fold(ll, n_chains = 4L)
  expect_equal(out$mcse_is_raw, as.numeric(d$mcse))
  expect_equal(out$k_is_raw, as.numeric(d$k))
})

# ── The environment of the file ────────────────────────────────────────

test_that("the methods file sees the shared names and no internal function", {
  shared <- c("method_entry", "fold_log_lik", "fold_n_chains",
              "psis_elpd_fold", "memo_get", "fold_obs", "ij_total_mcse",
              "truncgpd_mcse", "integrated_log_lik", "n_folds")
  expect_identical(.LB_METHOD_FILE_SHARE, shared)
  probe <- c(
    sprintf("shared <- c(%s)", paste(sprintf('"%s"', shared), collapse = ", ")),
    'for (nm in shared) if (!exists(nm)) stop(sprintf("missing %s", nm))',
    'if (!is.function(stats::sd)) stop("no stats")',
    'if (exists("resolve_model")) stop("resolve_model is visible")',
    'if (exists(".lb_fold_log_lik")) stop(".lb_fold_log_lik is visible")')
  expect_identical(names(read_methods(local_methods_file(c(probe, IS_RAW)))),
                   "is_raw")
  ## An internal function is not visible, and the message names the file.
  f <- local_methods_file(c("x <- .lb_fold_log_lik()", IS_RAW))
  expect_error(read_methods(f), ".lb_fold_log_lik", fixed = TRUE)
  expect_error(read_methods(f), basename(f), fixed = TRUE)
})

test_that("an estimator of a methods file calls integrated_log_lik() and n_folds()", {
  ## The GQ pass is the part that needs CmdStan, and its result is the
  ## `integrated_log_lik_<mode>` entry of the memo. A pre-seeded memo
  ## therefore runs the whole estimator without a compiler, as in
  ## `test-est-integrated.R`.
  code <- c(
    'est_int_user <- function(ad, spec, full, fold, config, rep_id, sampling,',
    '                         memo) {',
    '  data <- memo_get(memo, "data", function() ad$load_data(spec))',
    '  nf <- n_folds(spec, data)',
    '  if (fold > nf) stop(sprintf("fold %d of %d folds", fold, nf))',
    '  ll <- integrated_log_lik(ad, spec, full, fold, mode = config$mode,',
    '                           memo = memo)',
    '  d <- psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))',
    '  list(elpd_int_user = as.numeric(d$elpd),',
    '       mcse_int_user = as.numeric(d$mcse),',
    '       k_int_user = as.numeric(d$k))',
    '}',
    'methods <- list(method_entry("int_user", estimate = est_int_user,',
    '  columns = c("elpd_int_user", "mcse_int_user", "k_int_user"),',
    '  needs = "integrated_log_lik", requires_program = "int",',
    '  config = list(mode = "an"), flag = "k_int_user",',
    '  description = "PSIS on the integrated fold log-likelihood"))')
  e <- read_methods(local_methods_file(code))$int_user
  expect_identical(e$needs, "integrated_log_lik")
  expect_identical(e$requires_program, "int")
  expect_identical(e$config$mode, "an")

  ## `sleep` is a brms LOO cell with an `int` program and one mode, so
  ## the memo key is `integrated_log_lik_an`. The fixture data has 5
  ## rows and the matrix has 6 columns, so fold 6 reaches the
  ## `n_folds()` check of the estimator.
  fx <- user_fixture()
  set.seed(20261109L)
  m <- matrix(stats::rnorm(nrow(fx$ll) * 6L, -2, 0.5), nrow(fx$ll), 6L)
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)
  out <- e$estimate(fx$ad, resolve_model("sleep"), fx$bundle, 4L, e$config,
                    1L, list(chains = 4L), memo)
  expect_identical(names(out), e$columns)
  ref <- psis_elpd_fold(m[, 4L], n_chains = 4L)
  expect_equal(out$elpd_int_user, as.numeric(ref$elpd))
  expect_equal(out$mcse_int_user, as.numeric(ref$mcse))
  expect_equal(out$k_int_user, as.numeric(ref$k))
  ## No GQ pass ran: the memo still holds the seeded matrix.
  expect_identical(memo_get(memo, "integrated_log_lik_an", function() NULL), m)
  ## `n_folds()` returned 5, the row count of the fixture data, although
  ## the matrix has 6 columns.
  expect_error(e$estimate(fx$ad, resolve_model("sleep"), fx$bundle, 6L,
                          e$config, 1L, list(chains = 4L), memo),
               "fold 6 of 5 folds", fixed = TRUE)
})

# ── A derived audit row ────────────────────────────────────────────────

test_that("read_methods() accepts a derived audit row of a user estimator", {
  my <- read_methods(local_methods_file(IS_RAW_PSIS))
  expect_identical(names(my), c("is_raw", "is_raw_psis"))
  d <- my$is_raw_psis
  expect_identical(d$kind, "derived")
  expect_identical(d$components, "is_raw")
  expect_identical(d$family, "user")
  expect_null(d$estimate)
  expect_length(d$needs, 0L)
  expect_false(d$headline)
  ## Its columns are columns of its component, which is not a clash.
  expect_true(all(d$columns %in% my$is_raw$columns))

  old <- .lb_push_methods(my)
  withr::defer(.lb_pop_methods(old))
  expect_identical(method_columns("is_raw_psis"), d$columns)
  ## The audit reads `elpd_<id>` of the derived row.
  expect_identical(.lb_elpd_col("is_raw_psis"), "elpd_is_raw_psis")
  ## No sweep runs it: the id as a string is refused, and the keyword
  ## selects built-in methods only.
  expect_error(resolve_methods("is_raw_psis"), "derived audit row")
  expect_identical(resolve_methods("is_raw"), "is_raw")
  expect_false("is_raw_psis" %in% resolve_methods("headline",
                                                  resolve_model("sleep")))
})

test_that("a derived audit row that breaks a rule is refused", {
  est_cols <- c("elpd_is_raw", "mcse_is_raw", "elpd_is_raw_psis",
                "mcse_is_raw_psis")
  mk_est <- function() method_entry("is_raw", columns = est_cols,
                                    estimate = function(...) list())
  mk_der <- function(...) method_entry("is_raw_psis", kind = "derived",
                                       components = "is_raw", ...)
  ok <- list(mk_est(), mk_der(columns = c("elpd_is_raw_psis",
                                          "mcse_is_raw_psis")))
  expect_identical(names(.lb_check_user_methods(ok, "methods")),
                   c("is_raw", "is_raw_psis"))
  ## `mcse_<id>` is not required; `elpd_<id>` is.
  expect_identical(names(.lb_check_user_methods(
    list(mk_est(), mk_der(columns = "elpd_is_raw_psis")), "methods")),
    c("is_raw", "is_raw_psis"))
  expect_error(.lb_check_user_methods(
    list(mk_est(), mk_der(columns = "mcse_is_raw_psis")), "methods"),
    "method is_raw_psis has no column elpd_is_raw_psis", fixed = TRUE)
  ## The component is not in the list.
  expect_error(.lb_check_user_methods(list(ok[[2L]]), "methods"),
               "names the component is_raw, which is not a user estimator",
               fixed = TRUE)
  ## The component is another derived row, not an estimator.
  chain <- mk_der(columns = "elpd_is_raw_psis")
  chain2 <- method_entry("is_raw_psis_x", kind = "derived",
                         components = "is_raw_psis",
                         columns = "elpd_is_raw_psis_x")
  expect_error(.lb_check_user_methods(list(mk_est(), chain, chain2),
                                      "methods"),
               "names the component is_raw_psis, which is not a user estimator",
               fixed = TRUE)
  ## More than one component.
  expect_error(.lb_check_user_methods(
    list(mk_est(), method_entry("is_raw_psis", kind = "derived",
                                components = c("is_raw", "psis"),
                                columns = "elpd_is_raw_psis")), "methods"),
    "needs exactly one id in `components`", fixed = TRUE)
  ## A column that the component does not write.
  expect_error(.lb_check_user_methods(
    list(mk_est(), mk_der(columns = c("elpd_is_raw_psis", "k_is_raw_psis"))),
    "methods"),
    "column(s) k_is_raw_psis that method is_raw does not write", fixed = TRUE)
  ## A column of the component that does not carry the derived id.
  expect_error(.lb_check_user_methods(
    list(mk_est(), mk_der(columns = c("elpd_is_raw_psis", "mcse_is_raw"))),
    "methods"), "has column(s) mcse_is_raw without its id", fixed = TRUE)
  ## method_entry() refuses an estimator field on a derived entry.
  for (extra in list(list(estimate = function(...) list()),
                     list(needs = "log_lik"),
                     list(rule = function(row) 0)))
    expect_error(do.call(method_entry,
                         c(list("d1", kind = "derived", components = "is_raw",
                                columns = "elpd_d1"), extra)),
                 "a derived row has no `estimate`, `rule` or `needs`",
                 fixed = TRUE)
  expect_error(method_entry("d1", kind = "derived", columns = "elpd_d1"),
               "a derived row needs `components`", fixed = TRUE)
  ## A composite is still built-in only.
  expect_error(.lb_check_user_methods(list(method_entry(
    "c1", kind = "composite", components = "psis", columns = "elpd_c1",
    rule = function(row) 0)), "methods"), "has kind 'composite'",
    fixed = TRUE)
})

test_that("a derived audit row takes the flag and mcse_total fields", {
  cols <- c("elpd_is_raw", "mcse_is_raw", "elpd_is_raw_psis",
            "mcse_is_raw_psis", "k_is_raw_psis", "mcse_is_raw_psis_total")
  est <- method_entry("is_raw", columns = cols,
                      estimate = function(...) list())
  der <- method_entry("is_raw_psis", kind = "derived", components = "is_raw",
                      columns = c("elpd_is_raw_psis", "mcse_is_raw_psis",
                                  "k_is_raw_psis", "mcse_is_raw_psis_total"),
                      flag = "k_is_raw_psis",
                      mcse_total = "mcse_is_raw_psis_total")
  out <- .lb_check_user_methods(list(est, der), "methods")
  expect_identical(out$is_raw_psis$flag, "k_is_raw_psis")
  expect_identical(out$is_raw_psis$mcse_total, "mcse_is_raw_psis_total")
  ## Both fields must be columns of the entry, as for an estimator.
  expect_error(method_entry("is_raw_psis", kind = "derived",
                            components = "is_raw", columns = "elpd_is_raw_psis",
                            mcse_total = "mcse_is_raw_psis"),
               "is not in `columns`", fixed = TRUE)
  expect_error(method_entry("is_raw_psis", kind = "derived",
                            components = "is_raw", columns = "elpd_is_raw_psis",
                            flag = "k_is_raw_psis"),
               "is not in `columns`", fixed = TRUE)
})

test_that("a derived audit row takes the scope of its component", {
  cols <- c("elpd_is_raw", "mcse_is_raw", "elpd_is_raw_psis")
  mk_est <- function(...) method_entry("is_raw", columns = cols,
                                       estimate = function(...) list(), ...)
  mk_der <- function(...) method_entry("is_raw_psis", kind = "derived",
                                       components = "is_raw",
                                       columns = "elpd_is_raw_psis", ...)
  ## The defaults of the row give way to the narrower component.
  out <- .lb_check_user_methods(
    list(mk_est(classes = "stan", fold_kinds = "logo",
                requires_program = "int"), mk_der()), "methods")
  d <- out$is_raw_psis
  expect_identical(d$classes, "stan")
  expect_identical(d$fold_kinds, "logo")
  expect_identical(d$requires_program, "int")
  ## A second check of the result changes nothing.
  expect_identical(.lb_check_user_methods(out, "methods"), out)
  ## A row narrower than its component keeps its own scope.
  out2 <- .lb_check_user_methods(
    list(mk_est(), mk_der(classes = "brms", requires_program = "int")),
    "methods")
  expect_identical(out2$is_raw_psis$classes, "brms")
  expect_identical(out2$is_raw_psis$fold_kinds, c("loo", "logo"))
  expect_identical(out2$is_raw_psis$requires_program, "int")
  expect_null(out2$is_raw$requires_program)
  ## No common value, or another program role, stops the check.
  expect_error(.lb_check_user_methods(
    list(mk_est(classes = "stan"), mk_der(classes = "brms")), "methods"),
    "derived row is_raw_psis: classes brms; component is_raw: classes stan",
    fixed = TRUE)
  expect_error(.lb_check_user_methods(
    list(mk_est(fold_kinds = "loo"), mk_der(fold_kinds = "logo")), "methods"),
    "derived row is_raw_psis: fold_kinds logo; component is_raw: fold_kinds loo",
    fixed = TRUE)
  expect_error(.lb_check_user_methods(
    list(mk_est(requires_program = "int"), mk_der(requires_program = "isc")),
    "methods"), "requires program \"isc\" and method is_raw requires \"int\"",
    fixed = TRUE)
})

test_that("the audit scores a derived row only where its component runs", {
  cols <- c("elpd_is_raw", "mcse_is_raw", "elpd_is_raw_psis")
  est <- function(...) method_entry("is_raw", columns = cols,
                                    estimate = function(...) list(), ...)
  der <- method_entry("is_raw_psis", kind = "derived", components = "is_raw",
                      columns = "elpd_is_raw_psis")
  ## Per-rep files that hold the columns of both rows, for example from
  ## an older definition of the component.
  df <- data.frame(elpd_is_raw = 0, mcse_is_raw = 0, elpd_is_raw_psis = 0)
  present <- function(entries, cell) {
    old <- .lb_push_methods(.lb_check_user_methods(entries, "methods"))
    on.exit(.lb_pop_methods(old))
    intersect(.lb_methods_present(df, resolve_model(cell)),
              c("is_raw", "is_raw_psis"))
  }
  ## A brms LOO cell, a stan LOO cell, and a brms LOO cell without the
  ## `int` program.
  expect_identical(resolve_model("sleep")$class, "brms")
  expect_identical(resolve_model("sleep")$fold_kind, "loo")
  expect_identical(resolve_model("phase2a")$class, "stan")
  expect_false("int" %in% names(resolve_model("voice")$programs))

  expect_identical(present(list(est(classes = "stan"), der), "sleep"),
                   character(0))
  expect_identical(present(list(est(classes = "stan"), der), "phase2a"),
                   c("is_raw", "is_raw_psis"))
  expect_identical(present(list(est(fold_kinds = "logo"), der), "sleep"),
                   character(0))
  expect_identical(present(list(est(requires_program = "int"), der), "voice"),
                   character(0))
  expect_identical(present(list(est(requires_program = "int"), der), "sleep"),
                   c("is_raw", "is_raw_psis"))
})

# ── One test per rule of a methods file ────────────────────────────────

test_that("a methods file that breaks a rule is refused", {
  bad <- list(
    none     = "x <- 1",
    empty    = "methods <- list()",
    notentry = 'methods <- list(list(id = "a1"))',
    notlist  = sprintf("methods <- %s", entry_code("a1")),
    badid    = sprintf("methods <- list(%s)", entry_code("1a")),
    dotid    = sprintf("methods <- list(%s)", entry_code("is.raw")),
    badname  = sprintf("methods <- list(b = %s)", entry_code("a1")),
    dup      = c(sprintf("e <- %s", entry_code("a1")), "methods <- list(e, e)"),
    builtin  = sprintf("methods <- list(%s)", entry_code("psis")),
    keyword  = sprintf("methods <- list(%s)", entry_code("headline")),
    oldid    = sprintf("methods <- list(%s)", entry_code("between")),
    composite = paste0('methods <- list(method_entry("c1", kind = "composite",',
                       ' columns = c("elpd_c1", "mcse_c1"),',
                       ' components = "psis", rule = function(row) 0))'),
    derived  = paste0('methods <- list(method_entry("d1", kind = "derived",',
                      ' columns = c("elpd_d1", "mcse_d1"),',
                      ' components = "psis"))'),
    family   = sprintf("methods <- list(%s)",
                       entry_code("a1", ', family = "psis"')),
    devdeps  = sprintf("methods <- list(%s)",
                       entry_code("a1", ', dev_deps = "iwmm"')),
    othercol = paste0('methods <- list(method_entry("a1",',
                      ' estimate = function(...) list(),',
                      ' columns = c("elpd_a1", "mcse_a1", "k_psis")))'),
    nomcse   = paste0('methods <- list(method_entry("a1",',
                      ' estimate = function(...) list(),',
                      ' columns = "elpd_a1"))'),
    error    = paste0('methods <- list(method_entry("a1",',
                      ' estimate = function(...) list(),',
                      ' columns = "elpd_a1", family = "nope"))'),
    ## Package internals are not visible inside the file.
    sandbox  = 'methods <- list(resolve_model("sleep"))')
  pat <- c(none = "assign a list", empty = "non-empty list",
           notentry = "not a method_entry", notlist = "wrap it in list()",
           badid = "invalid id", dotid = "invalid id",
           badname = "named 'b'", dup = "duplicate id",
           builtin = "built-in methods", keyword = "selection keywords",
           oldid = "old ids of built-in methods",
           composite = "has kind 'composite'",
           derived = "not a user estimator of this list",
           family = "has family 'psis'", devdeps = "declares `dev_deps`",
           othercol = "without its id", nomcse = "has no column mcse_a1",
           error = "`family` must be one of", sandbox = "resolve_model")
  for (nm in names(bad)) {
    f <- local_methods_file(bad[[nm]])
    expect_error(read_methods(f), pat[[nm]], fixed = TRUE, info = nm)
    ## Every message names the file.
    expect_error(read_methods(f), basename(f), fixed = TRUE, info = nm)
  }
  expect_error(read_methods(file.path(tempdir(), "no_such_methods.R")),
               "not found")
  expect_error(read_methods(c("a", "b")), "one file path")
  expect_error(read_methods(""), "one file path")
})

test_that("the check names its source and refuses an entry without estimate", {
  e <- read_methods(local_methods_file(IS_RAW))$is_raw
  e$estimate <- NULL
  expect_error(.lb_check_user_methods(list(e), "methods"),
               "methods: method is_raw needs an `estimate` function",
               fixed = TRUE)
  ## A list element that is not an entry, named by the caller's `where`.
  expect_error(.lb_check_user_methods(list(1), "my source"),
               "my source: element 1 of `methods` is not a method_entry()",
               fixed = TRUE)
  ## The check keys the result by id and sets `headline = FALSE`.
  e2 <- read_methods(local_methods_file(IS_RAW))$is_raw
  e2$headline <- TRUE
  out <- .lb_check_user_methods(list(e2), "methods")
  expect_identical(names(out), "is_raw")
  expect_false(out$is_raw$headline)
})

test_that("a column name that is not a syntactic R name is refused", {
  ## The id rule accepts `k_a1_k-hat`, and the column reaches the
  ## per-fold frame as given, so the name must be usable as a column
  ## name of a data frame.
  e <- method_entry("a1", estimate = function(...) list(),
                    columns = c("elpd_a1", "mcse_a1", "k_a1_k-hat"))
  expect_error(.lb_check_user_methods(list(e), "methods"), "k_a1_k-hat",
               fixed = TRUE)
  expect_error(.lb_check_user_methods(list(e), "methods"),
               "not syntactic R name", fixed = TRUE)
  f <- local_methods_file(paste0(
    'methods <- list(method_entry("a1", estimate = function(...) list(),',
    ' columns = c("elpd_a1", "mcse_a1", "k_a1_k-hat")))'))
  expect_error(read_methods(f), "not syntactic R name", fixed = TRUE)
  ## A column with letters, digits and `_` passes.
  ok <- method_entry("a1", estimate = function(...) list(),
                     columns = c("elpd_a1", "mcse_a1", "k_a1_khat"))
  expect_identical(names(.lb_check_user_methods(list(ok), "methods")), "a1")
})

test_that("a column of a built-in method or of another user method is refused", {
  ## `psis_ij` passes the id rules, but `mcse_psis_ij` is a `psis` column.
  f <- local_methods_file(sprintf("methods <- list(%s)", entry_code("psis_ij")))
  expect_error(read_methods(f), "mcse_psis_ij are also columns of another method",
               fixed = TRUE)
  ## Two user ids whose column sets overlap: `a` with `elpd_a_b`, and
  ## `a_b`.
  a <- method_entry("a", estimate = function(...) list(),
                    columns = c("elpd_a", "mcse_a", "elpd_a_b"))
  ab <- method_entry("a_b", estimate = function(...) list(),
                     columns = c("elpd_a_b", "mcse_a_b"))
  expect_error(.lb_check_user_methods(list(a, ab), "methods"),
               "elpd_a_b are also columns of another method", fixed = TRUE)
})

# ── The methods argument ───────────────────────────────────────────────

test_that("the methods argument takes ids, keywords, entries and lists", {
  my <- read_methods(local_methods_file(IS_RAW))

  a <- .lb_methods_arg("psis")
  expect_identical(a$ids, "psis")
  expect_length(a$entries, 0L)
  a <- .lb_methods_arg(c("headline", "psis"))
  expect_identical(a$ids, c("headline", "psis"))
  expect_length(a$entries, 0L)

  a <- .lb_methods_arg(my$is_raw)
  expect_identical(a$ids, "is_raw")
  expect_identical(names(a$entries), "is_raw")
  expect_identical(a$entries$is_raw, my$is_raw)

  a <- .lb_methods_arg(my)
  expect_identical(a$ids, "is_raw")
  expect_identical(names(a$entries), "is_raw")

  a <- .lb_methods_arg(list(my$is_raw, "psis", "headline"))
  expect_identical(a$ids, c("is_raw", "psis", "headline"))
  expect_identical(names(a$entries), "is_raw")

  ## A built-in entry passed as an object is its id.
  a <- .lb_methods_arg(METHOD_REGISTRY$psis)
  expect_identical(a$ids, "psis")
  expect_length(a$entries, 0L)

  ## A changed copy of a built-in entry is a user entry, so its id is
  ## refused.
  p2 <- METHOD_REGISTRY$psis
  p2$description <- "changed"
  expect_error(.lb_methods_arg(p2), "built-in methods")

  ## Refusals.
  expect_error(.lb_methods_arg(list(1)),
               "neither a method id nor a method_entry")
  expect_error(.lb_methods_arg(42), "give method ids")
  expect_error(.lb_methods_arg(list()), "no method given")
  expect_error(.lb_methods_arg(character(0)), "no method given")
  ## The name of the caller is in the message.
  expect_error(.lb_methods_arg(42, "build_audit(methods=)"),
               "build_audit(methods=): give method ids", fixed = TRUE)
})

test_that("a repeated method id is dropped and the first order stays", {
  my <- read_methods(local_methods_file(IS_RAW))
  ## `resolve_methods()` takes the unique ids, so a repeated id selects
  ## one method and does not stop the call.
  expect_identical(.lb_methods_arg(c("psis", "psis"))$ids, "psis")
  expect_identical(.lb_methods_arg(c("psis", "mixis", "psis"))$ids,
                   c("psis", "mixis"))
  ## One id as a string and as its entry names one method, in either
  ## order, and the entry is registered.
  a <- .lb_methods_arg(list(my$is_raw, "is_raw"))
  expect_identical(a$ids, "is_raw")
  expect_identical(names(a$entries), "is_raw")
  b <- .lb_methods_arg(list("is_raw", my$is_raw))
  expect_identical(b$ids, "is_raw")
  expect_identical(names(b$entries), "is_raw")
  ## The same entry twice is one method.
  twice <- .lb_methods_arg(list(my$is_raw, my$is_raw))
  expect_identical(twice$ids, "is_raw")
  expect_length(twice$entries, 1L)
  ## Two different entries under one id are an error.
  other <- my$is_raw
  other$config <- list(scale = 2)
  expect_error(.lb_methods_arg(list(my$is_raw, other)), "duplicate id")

  ## A sweep of a repeated id plans the method once.
  pl <- plan_sweep("sleep", methods = c("psis", "psis"), reps = 2,
                   allow_reduced_reps = TRUE)
  expect_identical(pl$args$methods, "psis")
  expect_identical(as.data.frame(pl)$methods, "psis")
  ## An empty selection stops with a message that names the two
  ## keywords.
  for (fn in list(plan_sweep, run_sweep))
    expect_error(fn("sleep", methods = character(0), reps = 2,
                    allow_reduced_reps = TRUE),
                 "methods: give method ids, or \"headline\" or \"reference\"",
                 fixed = TRUE)
})

test_that("every entry of a methods file names the file", {
  f <- local_methods_file(IS_RAW)
  my <- read_methods(f)
  expect_identical(attr(my$is_raw, "methods_file"), normalizePath(f))
  ## A subset of the list, and a list built by hand, drop the attribute
  ## of the list and keep the attribute of the entry.
  expect_null(attr(my["is_raw"], "file"))
  expect_identical(.lb_methods_list_file(my["is_raw"]), normalizePath(f))
  expect_identical(.lb_methods_list_file(c(list("psis"), my)),
                   normalizePath(f))
  expect_identical(.lb_methods_list_file(my), normalizePath(f))
  ## An entry built in a session names no file.
  e <- method_entry("u1", estimate = function(...) list(),
                    columns = c("elpd_u1", "mcse_u1"))
  expect_null(.lb_method_entry_file(e))
  expect_null(.lb_methods_list_file(list(u1 = e)))
  ## The attribute is not part of the digest of the definition, and the
  ## checks accept the entry.
  bare <- my$is_raw
  attr(bare, "methods_file") <- NULL
  expect_identical(.lb_method_md5(bare), .lb_method_md5(my$is_raw))
  expect_identical(names(.lb_check_user_methods(list(my$is_raw), "methods")),
                   "is_raw")
})

test_that("an entry of a methods file registers and resolves by id", {
  my <- read_methods(local_methods_file(IS_RAW))
  old <- .lb_push_methods(.lb_methods_arg(my)$entries)
  withr::defer(.lb_pop_methods(old))
  expect_identical(.lb_find_method("is_raw")$id, "is_raw")
  expect_identical(resolve_methods("is_raw"), "is_raw")
  expect_identical(method_columns("is_raw"),
                   c("elpd_is_raw", "mcse_is_raw", "k_is_raw"))
  ## The keyword selects the built-in methods only.
  expect_false("is_raw" %in% resolve_methods("headline", resolve_model("sleep")))
})
