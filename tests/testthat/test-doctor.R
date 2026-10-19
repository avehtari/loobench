## test-doctor.R --- lb_doctor(): the installation check. Nothing here
## needs CmdStan: the CmdStan rows use a missing and a fake directory.

## A directory that looks like a CmdStan installation of version 2.39.0.
fake_cmdstan <- function(env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  writeLines(c("## CmdStan makefile", "CMDSTAN_VERSION := 2.39.0"), file.path(d, "makefile"))
  d
}

test_that("a missing CmdStan path fails and names the fix", {
  r <- lb_doctor(root = withr::local_tempdir(),
                 cmdstan = file.path(tempdir(), "no_such_cmdstan"))
  row <- r$checks[r$checks$item == "CmdStan", ]
  expect_identical(row$status, "fail")
  expect_match(row$value, "does not exist")
  expect_match(row$fix, "install_cmdstan", fixed = TRUE)
  expect_false(r$ok)
  expect_output(print(r), "lb_doctor: FAIL")
})

test_that("the CmdStan version comes from the makefile", {
  r <- lb_doctor(root = withr::local_tempdir(), cmdstan = fake_cmdstan())
  row <- r$checks[r$checks$item == "CmdStan", ]
  expect_identical(row$status, "ok")
  expect_match(row$value, "2.39.0", fixed = TRUE)
  ## A directory without a CmdStan makefile fails.
  r2 <- lb_doctor(root = withr::local_tempdir(), cmdstan = withr::local_tempdir())
  expect_identical(r2$checks$status[r2$checks$item == "CmdStan"], "fail")
})

test_that("the results root: writable, made later, protected", {
  cs <- fake_cmdstan()
  root <- withr::local_tempdir()
  r <- lb_doctor(root = root, cmdstan = cs)
  expect_identical(r$checks$status[r$checks$item == "results root"], "ok")
  expect_match(r$checks$value[r$checks$item == "results root"], "writable")
  ## The write probe leaves nothing behind.
  expect_length(list.files(root, all.files = TRUE, no.. = TRUE), 0L)
  r2 <- lb_doctor(root = file.path(root, "new"), cmdstan = cs)
  expect_match(r2$checks$value[r2$checks$item == "results root"], "made at the first sweep")
  withr::local_envvar(LOOBENCH_PROTECTED_ROOTS = root)
  r3 <- lb_doctor(root = file.path(root, "inside"), cmdstan = cs)
  expect_identical(r3$checks$status[r3$checks$item == "results root"], "fail")
  expect_match(r3$checks$value[r3$checks$item == "results root"], "protected root")
})

test_that("the package rows name every needed package", {
  r <- lb_doctor(root = withr::local_tempdir(), cmdstan = fake_cmdstan())
  pk <- sub("^package ", "", r$checks$item[startsWith(r$checks$item, "package ")])
  expect_setequal(pk, names(.LB_DOCTOR_PACKAGES))
  expect_identical(r$checks$status[r$checks$item == "package jsonlite"], "ok")
  expect_true(all(c("iwmm", "SLURM", "site") %in% r$checks$item))
  expect_false("bridgesampling" %in% r$checks$item)
})
