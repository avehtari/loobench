## test-io.R --- the guarded writer and the one path convention.

test_that("safe_saveRDS round-trips through a temp file", {
  dir <- new_tempdir()
  path <- file.path(dir, "obj.rds")
  out <- safe_saveRDS(list(a = 1:3, b = "x"), path)
  expect_true(file.exists(out))
  expect_identical(readRDS(out)$a, 1:3)
  ## no temp leftovers in the destination directory
  expect_identical(list.files(dir), "obj.rds")
})

test_that("safe_saveRDS creates the destination directory", {
  dir <- new_tempdir()
  path <- file.path(dir, "a", "b", "obj.rds")
  safe_saveRDS(1:2, path)
  expect_identical(readRDS(path), 1:2)
})

test_that("safe_saveRDS refuses to write through a symlink", {
  dir <- new_tempdir()
  target <- file.path(dir, "canonical.rds")
  saveRDS("canonical", target)
  link <- file.path(dir, "link.rds")
  skip_if_not(file.symlink(target, link), "filesystem does not support symlinks")

  safe_saveRDS("new", link)
  ## the writer removes the link and writes a real file; the canonical
  ## file behind the link stays unchanged.
  expect_false(nzchar(Sys.readlink(link)))
  expect_identical(readRDS(link), "new")
  expect_identical(readRDS(target), "canonical")
})

test_that("safe_saveRDS refuses a protected tree", {
  dir <- new_tempdir()
  protected <- file.path(dir, "refs")
  dir.create(protected)
  path <- file.path(protected, "obj.rds")
  expect_error(safe_saveRDS(1, path, protect = protected), "protected tree")
  ## a sibling whose name only starts with the prefix is not protected
  sibling <- file.path(dir, "refs_bfre")
  dir.create(sibling)
  expect_silent(safe_saveRDS(1, file.path(sibling, "obj.rds"), protect = protected))
  ## and the explicit opt-out works
  expect_identical(readRDS(safe_saveRDS(1, path, protect = protected,
                                        allow_protected = TRUE)), 1)
})

test_that("safe_saveRDS honours overwrite = FALSE", {
  dir <- new_tempdir()
  path <- file.path(dir, "obj.rds")
  safe_saveRDS("first", path)
  expect_error(safe_saveRDS("second", path, overwrite = FALSE), "overwrite = FALSE")
  expect_identical(readRDS(path), "first")
})

test_that("output paths follow the one convention", {
  spec <- list(id = "sleep_group")
  expect_identical(resume_dir_for(spec, 4000, root = "refs_loobench"),
                   "refs_loobench/sleep_group/S4000")
  expect_identical(resume_dir_for(spec, 4000, tag = "ij", root = "refs_loobench"),
                   "refs_loobench/sleep_group/S4000_ij")
  dir <- resume_dir_for(spec, 16000, root = "refs_loobench")
  expect_identical(dir, "refs_loobench/sleep_group/S16000")
  expect_identical(fold_ckpt_path(dir, spec, 7, 12),
                   "refs_loobench/sleep_group/S16000/sleep_group_rep007_folds/fold0012.rds")
  expect_identical(per_rep_path(dir, spec, 7),
                   "refs_loobench/sleep_group/S16000/sleep_group_rep007.rds")
  ## the cell id is used verbatim: no `_group` stripping
  expect_true(grepl("sleep_group_rep100_folds", fold_ckpt_path(dir, spec, 100, 1)))
})

test_that("copy_stan_with_includes follows includes transitively", {
  src_dir <- new_tempdir()
  dest_dir <- new_tempdir()
  writeLines(c("#include helper.stanfunctions", "model {}"),
             file.path(src_dir, "top.stan"))
  writeLines(c('#include "deep.stanfunctions"', "real f(real x) { return x; }"),
             file.path(src_dir, "helper.stanfunctions"))
  writeLines("real g(real x) { return x; }", file.path(src_dir, "deep.stanfunctions"))

  dest <- copy_stan_with_includes(file.path(src_dir, "top.stan"), dest_dir)
  expect_identical(basename(dest), "top.stan")
  expect_setequal(list.files(dest_dir),
                  c("top.stan", "helper.stanfunctions", "deep.stanfunctions"))
})

test_that("copy_stan_with_includes names a missing include", {
  src_dir <- new_tempdir()
  dest_dir <- new_tempdir()
  writeLines(c("#include absent.stanfunctions", "model {}"),
             file.path(src_dir, "top.stan"))
  expect_error(copy_stan_with_includes(file.path(src_dir, "top.stan"), dest_dir),
               "absent.stanfunctions")
})
