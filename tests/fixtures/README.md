# Test fixtures

One `.rds` per cell, named `<cell>_S<S>.rds` (for example
`sleep_S1000.rds`). A fixture is a captured bundle of loobench fits of
one cell: the full fit and the first fold refits. Tests apply the
estimators to these bundles, so they run without CmdStan and without a
new fit.

The fixtures are **not shipped** with the package and are not in git.
A test that needs a fixture skips when the file is missing.

## What a fixture is

A fixture holds bundles produced by the package adapters
(`R/adapter.R`). Two computations on the same fixture see the same
draws, so any difference between them is a code difference, not Monte
Carlo noise.

## What one file contains

| element | content |
|---|---|
| `cell`, `S` | cell id and total post-warmup draws |
| `class`, `fold_kind`, `n_obs`, `n_folds` | cell shape, from the registry |
| `rep_id`, `sampling`, `seeds` | `rep_id = 1`; `sampling_for(cell, S)`; `seed_for()` for the full fit and each fold |
| `full` | the full-data bundle, stripped (see below) |
| `folds` | named list `"1"`, `"2"`, `"3"`: the fold refits, stripped |
| `fold_obs` | named list: held-out observation indices per fold, from `fold_obs()` |
| `n_upars` | rows used for `upars` / `log_dens` (50) |
| `thinned` | `TRUE` when the size limit removed generated quantities |
| `created`, `cmdstan`, `r_version`, `loobench_sha` | provenance; `loobench_sha` is `NA` when the capture tree has no `.git` |

Each bundle in `full` and `folds` is an `lb_bundle` and passes
`validate_bundle()`:

| element | content |
|---|---|
| `draws` | `posterior::draws_matrix`, chains merged, `S` rows |
| `log_lik` | `S x N` matrix, or `NULL` when the cell has none |
| `standata` | the Stan data list the fit ran on (a fold bundle of a brms cell keeps all `N` rows with `weights = 0` on the held-out rows) |
| `diag`, `meta` | as in `fit_bundle()` |
| `upars` | `50 x D` unconstrained draws, `ad$unconstrain()` on the first 50 rows |
| `log_dens` | length-50 numeric, `ad$log_density(bundle, upars)`, Jacobian included |
| `constrained_50` | the first 50 rows of `draws`, i.e. the rows `upars` was built from |
| `gq_vars` | generated-quantity names other than `log_lik` |
| `fit`, `model` | **`NULL`** |

`fit` and `model` are `NULL` on purpose. A `CmdStanMCMC` and a
`CmdStanModel` hold paths into the job's temporary directory and a
pointer to a compiled executable, so they are not valid after a
transfer between hosts. `upars` and `log_dens` are evaluated **before** the fit
is dropped, so a fixture can still test the bridge-sampling interface on
50 draws. An estimator that needs `$log_prob()` on arbitrary draws
cannot run on a fixture.

## Size

The target is **< 20 MB per file**. `save_fixture()` checks the written
size. Above the target it rewrites the file with the generated
quantities other than `log_lik` removed from `draws` and
`constrained_50` (`thin_fixture_draws()`), sets `thinned = TRUE`, and
logs one line with the old and the new size. Parameters, transformed
parameters, `log_lik`, `upars` and `log_dens` are never removed.

## How a test uses a fixture

A missing fixture skips the test; it never fails it.

```r
path <- fixture_path("sleep", 1000)          # tests/fixtures/sleep_S1000.rds
test_that("est_psis gives finite columns on sleep", {
  skip_if_not(file.exists(path), "fixture not available")
  fx <- load_fixture(path)
  b  <- fx$full
  obs <- fx$fold_obs[["1"]]
  ...
})
```

`load_fixture()` checks the fields. Call
`skip_if_not(file.exists(path))` first, so that a machine without the
fixtures reports skips and not errors.
