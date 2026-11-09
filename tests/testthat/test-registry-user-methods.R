## test-registry-user-methods.R --- methods defined outside the package
## (`R/registry_user_methods.R`): the call-scoped registration and the
## active method set that the accessors, `resolve_methods()`, the
## schema and the audit read.

## A minimal estimator entry. The `estimate` function returns the two
## columns of the entry, so the contract of `method_entry()` holds.
fake_entry <- function(id = "fake_user", value = 0, ...) {
  cols <- sprintf(c("elpd_%s", "mcse_%s"), id)
  method_entry(id = id, family = "psis",
               estimate = function(...) stats::setNames(list(value, 0), cols),
               columns = cols, needs = "log_lik", headline = FALSE, ...)
}

FAKE <- fake_entry()

## Register `entries` for one test and restore the previous state when
## the test ends.
local_methods <- function(entries, env = parent.frame()) {
  old <- .lb_push_methods(entries)
  withr::defer(.lb_pop_methods(old), envir = env)
  invisible(entries)
}

test_that("a registered method joins the method set after the built-ins", {
  expect_null(.lb_find_method("fake_user"))
  est0 <- method_ids("estimator")
  n0 <- length(method_ids())
  local_methods(list(fake_user = FAKE))

  expect_identical(.lb_find_method("fake_user"), FAKE)
  ## A built-in id still resolves to the built-in entry.
  expect_identical(.lb_find_method("psis"), METHOD_REGISTRY$psis)
  expect_null(.lb_find_method("nope"))
  expect_null(.lb_find_method(NA_character_))
  expect_null(.lb_find_method(c("psis", "fake_user")))

  expect_identical(method_ids("estimator"), c(est0, "fake_user"))
  expect_length(method_ids(), n0 + 1L)
  expect_identical(names(.lb_user_methods()), "fake_user")
  expect_identical(names(.lb_method_set()),
                   c(names(METHOD_REGISTRY), "fake_user"))

  expect_identical(method_columns("fake_user"),
                   c("elpd_fake_user", "mcse_fake_user"))
  expect_identical(resolve_methods("fake_user"), "fake_user")
  expect_identical(composite_columns(c("psis", "fake_user")), character(0))
})

test_that("the headline keyword keeps the built-in methods only", {
  local_methods(list(fake_user = FAKE))
  spec <- resolve_model("sleep")
  hl <- resolve_methods("headline", spec)
  expect_false("fake_user" %in% hl)
  expect_true("psis" %in% hl)
  ## Named by id, the method resolves on the same cell.
  expect_identical(resolve_methods(c("psis", "fake_user"), spec),
                   c("psis", "fake_user"))
})

test_that("the schema of a selection has the columns of a user method", {
  local_methods(list(fake_user = FAKE))
  s <- schema_for(c("psis", "fake_user"))
  expect_true(all(KEY_COLUMNS %in% s))
  expect_true(all(method_columns("psis") %in% s))
  expect_true(all(c("elpd_fake_user", "mcse_fake_user") %in% s))
  expect_identical(check_schema(data.frame(elpd_fake_user = 0), "fake_user"),
                   c(KEY_COLUMNS, "mcse_fake_user"))
})

test_that(".method_valid_for reads the classes and fold kinds of a user method", {
  logo_only <- fake_entry("fake_logo", fold_kinds = "logo", classes = "stan")
  local_methods(list(fake_user = FAKE, fake_logo = logo_only))
  spec <- resolve_model("sleep")
  expect_identical(spec$class, "brms")
  expect_identical(spec$fold_kind, "loo")
  expect_true(.method_valid_for("fake_user", spec))
  expect_false(.method_valid_for("fake_logo", spec))
  expect_error(resolve_methods("fake_logo", spec), "are not valid on cell")
})

test_that("the audit scores a user method column", {
  local_methods(list(fake_user = FAKE))
  expect_identical(.lb_elpd_col("fake_user"), "elpd_fake_user")
  d <- data.frame(rep_id = 1L, fold = 1:2, elpd_fake_user = c(-1, -2),
                  mcse_fake_user = c(0.1, 0.1))
  per_rep <- aggregate_per_rep(d, "fake_user")
  expect_equal(per_rep$total, -3)
  expect_equal(per_rep$mcse_total, sqrt(0.02))
  expect_true("fake_user" %in% .lb_methods_present(d, resolve_model("sleep")))
})

test_that("the pop restores the built-in method set", {
  est0 <- method_ids("estimator")
  n0 <- length(method_ids())
  old <- .lb_push_methods(list(fake_user = FAKE))
  expect_identical(old, list())
  .lb_pop_methods(old)

  expect_null(.lb_find_method("fake_user"))
  expect_identical(.lb_user_methods(), list())
  expect_identical(names(.lb_method_set()), names(METHOD_REGISTRY))
  expect_identical(method_ids("estimator"), est0)
  expect_length(method_ids(), n0)
  expect_error(resolve_methods("fake_user"), "unknown method id")
  expect_error(method_columns("fake_user"), "unknown method id")
  expect_error(schema_for("fake_user"), "unknown method id")
})

test_that("a copy of an entry is the same definition, another value is not", {
  ## A sweep sends its entries to the daemons in the task runtime, and a
  ## daemon deserializes that runtime once per task. The second task
  ## therefore pushes a copy of the entry that the first one registered.
  my <- read_methods(local_methods_file(IS_RAW))
  a <- my$is_raw
  b <- unserialize(serialize(a, NULL))
  expect_false(identical(a, b))
  expect_true(.lb_same_method_entry(a, b))
  local_methods(list(is_raw = a))
  expect_identical(names(.lb_push_methods(list(is_raw = b))), "is_raw")
  expect_identical(names(.lb_user_methods()), "is_raw")

  ## A copy of an entry that a session built is the same definition too.
  expect_true(.lb_same_method_entry(FAKE, unserialize(serialize(FAKE, NULL))))
  ## Two estimators with the same text that read different values from
  ## their environments are two definitions.
  v1 <- fake_entry("fake_user", value = 1)
  expect_identical(.lb_method_md5(FAKE), .lb_method_md5(v1))
  expect_false(.lb_same_method_entry(FAKE, v1))
  ## An entry with another field is another definition too.
  other <- a
  other$description <- "another method"
  expect_false(.lb_same_method_entry(a, other))
})

test_that("a built-in id and a second entry with one id are errors", {
  expect_error(.lb_push_methods(list(psis = FAKE)), "built-in method")
  expect_null(.lb_find_method("fake_user"))
  expect_error(.lb_push_methods(list(FAKE)), "named by method id")

  local_methods(list(fake_user = FAKE))
  other <- fake_entry("fake_user", value = 1)
  expect_error(.lb_push_methods(list(fake_user = other)),
               "two different method_entry() objects", fixed = TRUE)
  ## The same entry twice is not an error.
  expect_identical(names(.lb_push_methods(list(fake_user = FAKE))), "fake_user")
  expect_identical(.lb_find_method("fake_user"), FAKE)
})
