## test-folds.R --- fold counts, fold membership, dispatch batches.

## Synthetic cells: the fold logic must be testable without the 18 GB of
## real data. The tests build specs with the registry constructor and give
## them hand-made data of the two supported shapes.

logo_spec <- model_entry(
  id = "toy_group", class = "brms", fold_kind = "logo", family = "gaussian",
  data = "extdata/toy_brms.rds", stan = "stan/toy_brms_w.stan",
  group_col = "g", integration = "an")

loo_spec <- model_entry(
  id = "toy", class = "brms", fold_kind = "loo", family = "gaussian",
  data = "extdata/toy_brms.rds", stan = "stan/toy_brms_w.stan")

stan_spec <- model_entry(
  id = "toy_stan", class = "stan", fold_kind = "loo", family = "binomial",
  data = "extdata/toy_stan_data.rds", stan = "stan/toy_stan.stan")

## Groups out of order and unbalanced, so an implementation that assumes
## sortedness or equal sizes fails.
logo_data <- list(data = data.frame(
  g = c("b", "a", "b", "c", "a", "b"),
  y = 1:6,
  stringsAsFactors = FALSE))

test_that("partition_folds batches fold ids in order", {
  expect_equal(partition_folds(10, 4), list(1:4, 5:8, 9:10))
  expect_equal(partition_folds(8, 4), list(1:4, 5:8))
  expect_equal(partition_folds(3, 1), list(1L, 2L, 3L))
  expect_equal(partition_folds(3, 10), list(1:3))
  expect_equal(partition_folds(3, 3), list(1:3))
  expect_equal(partition_folds(0, 4), list())
})

test_that("partition_folds honours a fold subset", {
  expect_equal(partition_folds(10, 2, fold_subset = c(3L, 7L, 9L)),
               list(c(3L, 7L), 9L))
  expect_equal(partition_folds(10, 5, fold_subset = 4L), list(4L))
})

test_that("partition_folds rejects a nonsense batch size", {
  expect_error(partition_folds(10, 0), "batch_size must be >= 1")
  expect_error(partition_folds(10, -2), "batch_size must be >= 1")
})

test_that("n_folds is one fold per observation for loo cells", {
  expect_equal(n_folds(loo_spec, logo_data), 6L)
  expect_equal(n_folds(stan_spec, list(weights = rep(1, 12), N = 12L)), 12L)
  ## `weights` has priority over `N`, and `N` is the documented fallback.
  expect_equal(n_folds(stan_spec, list(N = 7L)), 7L)
  expect_error(n_folds(stan_spec, list(y = 1:3)), "neither \\$weights nor \\$N")
})

test_that("n_folds is one fold per group for logo cells", {
  expect_equal(n_folds(logo_spec, logo_data), 3L)
  expect_error(n_folds(logo_spec, list(x = 1)), "no \\$data element")
})

test_that("fold_obs returns the observations of one group, groups sorted", {
  expect_equal(fold_obs(logo_spec, logo_data, 1), c(2L, 5L))   # "a"
  expect_equal(fold_obs(logo_spec, logo_data, 2), c(1L, 3L, 6L)) # "b"
  expect_equal(fold_obs(logo_spec, logo_data, 3), 4L)            # "c"
})

test_that("fold_obs follows factor level order, not appearance order", {
  fdata <- list(data = data.frame(
    g = factor(c("b", "a", "b"), levels = c("b", "a"))))
  expect_equal(fold_obs(logo_spec, fdata, 1), c(1L, 3L))  # level "b" is first
  expect_equal(fold_obs(logo_spec, fdata, 2), 2L)
})

test_that("fold_obs is the fold id itself for loo cells", {
  expect_equal(fold_obs(loo_spec, logo_data, 4), 4L)
  expect_equal(fold_obs(stan_spec, list(weights = rep(1, 5)), 5), 5L)
})

test_that("fold_obs rejects folds outside the range", {
  expect_error(fold_obs(logo_spec, logo_data, 4), "outside 1:3")
  expect_error(fold_obs(logo_spec, logo_data, 0), "outside 1:3")
  expect_error(fold_obs(loo_spec, logo_data, 7), "outside 1:6")
})

test_that("group_index agrees with fold_obs on every fold", {
  gi <- group_index(logo_spec, logo_data)
  expect_equal(gi, c(2L, 1L, 2L, 3L, 1L, 2L))
  for (f in seq_len(n_folds(logo_spec, logo_data)))
    expect_equal(fold_obs(logo_spec, logo_data, f), which(gi == f))
  expect_equal(group_index(loo_spec, logo_data), 1:6)
  expect_error(group_index(logo_spec, list(data = data.frame(z = 1:3))),
               "group column g not found")
})

test_that("class stan LOGO reads the group vector of the Stan data list", {
  stan_logo <- model_entry(
    id = "toy_stan_group", class = "stan", fold_kind = "logo", family = "gaussian",
    data = "extdata/toy_stan_data.rds", stan = "stan/toy_stan.stan", group_col = "grp")
  ## Groups out of order and unbalanced; fold g = value g.
  sd <- list(N = 6L, grp = c(2L, 1L, 2L, 3L, 1L, 2L), weights = rep(1, 6))
  expect_equal(n_folds(stan_logo, sd), 3L)
  expect_equal(fold_obs(stan_logo, sd, 1), c(2L, 5L))
  expect_equal(fold_obs(stan_logo, sd, 2), c(1L, 3L, 6L))
  expect_equal(fold_obs(stan_logo, sd, 3), 4L)
  expect_equal(group_index(stan_logo, sd), sd$grp)
  expect_error(n_folds(stan_logo, list(N = 6L, weights = rep(1, 6))),
               "group vector grp not found")
})

test_that("an NA in the group vector is refused by every fold function", {
  ## `unique()` counts NA as a group and `sort()` drops it, so a fold id
  ## would point past the last group and `fold_obs()` would return no
  ## observation.
  na_data <- list(data = data.frame(g = c("b", NA, "b", "c"),
                                    stringsAsFactors = FALSE))
  for (f in list(function() n_folds(logo_spec, na_data),
                 function() group_index(logo_spec, na_data),
                 function() fold_obs(logo_spec, na_data, 1)))
    expect_error(f(), "group column g has NA")
  ## Class stan: the group vector of the Stan data list.
  stan_logo <- model_entry(
    id = "toy_stan_group", class = "stan", fold_kind = "logo",
    family = "gaussian", data = "extdata/toy_stan_data.rds",
    stan = "stan/toy_stan.stan", group_col = "grp")
  sd_na <- list(N = 4L, grp = c(1L, NA, 2L, 1L), weights = rep(1, 4))
  for (f in list(function() n_folds(stan_logo, sd_na),
                 function() group_index(stan_logo, sd_na),
                 function() fold_obs(stan_logo, sd_na, 1)))
    expect_error(f(), "group vector grp has NA")
  ## Every message names the cell.
  expect_error(n_folds(logo_spec, na_data), "toy_group")
  ## A LOO cell has no group vector, so an NA in that column is no error.
  expect_equal(n_folds(loo_spec, na_data), 4L)
})

test_that("fold_obs stops when a fold holds no observation", {
  ## The fold count and the group vector must describe the same data. An
  ## empty fold would give an empty log-likelihood column selection.
  calls <- 0L
  testthat::local_mocked_bindings(
    .lb_group_vector = function(spec, data, who) {
      calls <<- calls + 1L
      if (calls == 1L) c("a", "b", "c") else c("a", "b")
    })
  expect_error(fold_obs(logo_spec, logo_data, 3), "holds no observation")
})

test_that("folds of a registry cell resolve from its id", {
  ## `spec` may be an id: the helpers resolve it like the adapters do.
  expect_equal(n_folds("sleep", list(data = data.frame(y = 1:180))), 180L)
  expect_equal(fold_obs("sleep", list(data = data.frame(y = 1:180)), 12), 12L)
  expect_error(n_folds("phase3", list(y = 1:3)), "neither \\$weights nor \\$N")
})
