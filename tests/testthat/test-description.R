## test-description.R --- rules for the DESCRIPTION file.

test_that("Imports puts no version on a package that lb_load_dev_deps() loads", {
  ## `devtools::load_all()` checks the versions of Imports before
  ## `lb_load_dev_deps()` loads the development checkouts. A cluster with
  ## an older installed copy then fails at the first line of every
  ## script and every daemon. `lb_doctor()` checks the loaded versions.
  f <- test_path("..", "..", "DESCRIPTION")
  skip_if_not(file.exists(f))
  imports <- read.dcf(f, fields = "Imports")[1L, 1L]
  items <- trimws(strsplit(imports, ",", fixed = TRUE)[[1L]])
  for (pkg in names(.lb_dev_dep_dirs())) {
    hit <- items[grepl(sprintf("^%s\\b", pkg), items)]
    expect_false(any(grepl("(", hit, fixed = TRUE)), info = pkg)
  }
})
