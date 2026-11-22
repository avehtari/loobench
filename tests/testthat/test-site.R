## test-site.R --- site entries, site files and the preamble they give.
##
## No cluster and no CmdStan: a preamble is a string.

## A fixed copy of the preamble template for the test site
## `sites/testslurm.R` (a site with shell lines, a CmdStan path from the
## environment and a per-job temporary directory). The site file must
## give these bytes.
frozen_preamble <- function(site, job_name, time, mem, cpus, runtime = list(),
                            output = "") {
  module <- "module load r/4.5 cmdstan"
  cmdstan <- runtime$cmdstan
  if (is.null(cmdstan)) cmdstan <- Sys.getenv("LB_TEST_SITE_CMDSTAN", "")
  exports <- .lb_export_lines(.lb_config_exports(site, cmdstan, runtime$r_libs_user))
  cpus <- as.integer(cpus)
  out_line <- if (length(output) == 1L && !is.na(output) && nzchar(output))
    sprintf("\n  #SBATCH --output=%s", output) else ""
  sprintf("
  #SBATCH --job-name=%s
  #SBATCH --time=%s
  #SBATCH --mem=%s
  #SBATCH --cpus-per-task=%d%s
  set -e -o pipefail
  source /etc/profile
  %s
  export OMP_NUM_THREADS=1
  export OPENBLAS_NUM_THREADS=1
  export MKL_NUM_THREADS=1
  export OMP_PROC_BIND=false
  export GOMP_CPU_AFFINITY=
  export WALLGUARD_SELFCANCEL=1
%s
  export TMPDIR=/tmp/${USER}_${SLURM_JOB_ID}
  mkdir -p $TMPDIR
  trap 'rm -rf $TMPDIR; echo \"[job] removed $TMPDIR\"' EXIT
  trap 'exit 143' TERM
", job_name, time, mem, cpus, out_line, module, exports)
}

## The SBATCH lines of a preamble, without the indent.
sbatch_lines <- function(p) {
  l <- trimws(strsplit(p, "\n", fixed = TRUE)[[1L]])
  l[startsWith(l, "#SBATCH")]
}

test_that("a built-in site file gives the frozen preamble byte for byte", {
  envs <- list(
    none = c(LB_TEST_SITE_CMDSTAN = NA, LOOBENCH_PROTECTED_ROOTS = NA,
             R_LIBS_USER = NA),
    set = c(LB_TEST_SITE_CMDSTAN = "/s/cmdstan x", LOOBENCH_PROTECTED_ROOTS = "/a:/b",
            R_LIBS_USER = "/home/u/R"))
  runtimes <- list(list(), list(cmdstan = "/opt/cs"), list(r_libs_user = ""),
                   list(cmdstan = "/opt/cs", r_libs_user = "/x/R"))
  sites <- "testslurm"
  expect_true("testslurm" %in% .lb_builtin_sites())
  n <- 0L
  for (en in names(envs)) withr::with_envvar(envs[[en]], {
    for (site in sites) for (rt in runtimes)
      for (out in c("", "/x/logs/daemons/lbtest/%j.out")) {
        new <- .lb_cluster_preamble(site, "lbtest", "04:00:00", "16G", 4L, rt,
                                    output = out)
        old <- frozen_preamble(site, "lbtest", "04:00:00", "16G", 4L, rt,
                               output = out)
        expect_identical(new, old, info = paste(en, site, out))
        ## The name and the read_site() object give the same bytes.
        expect_identical(.lb_cluster_preamble(read_site(site), "lbtest",
                                              "04:00:00", "16G", 4L, rt,
                                              output = out), old)
        n <- n + 1L
      }
  })
  expect_identical(n, 16L * length(sites))
})

test_that("a site file gives the expected #SBATCH lines", {
  d <- withr::local_tempdir()
  f <- file.path(d, "site.R")
  writeLines(c(
    'site <- site_entry(',
    '  name = "mycluster",',
    '  shell_setup = c("source /etc/profile", "module load r cmdstan"),',
    '  account = "myproject", partition = "batch",',
    '  extra_sbatch = c("--qos=normal", "--constraint=avx2"),',
    '  rlibs = "/proj/R lib", cmdstan = "/proj/cmdstan",',
    '  tmpdir = "/tmp/${USER}_${SLURM_JOB_ID}")'), f)
  s <- read_site(f)
  expect_s3_class(s, "lb_site")
  expect_identical(attr(s, "file"), normalizePath(f))
  p <- .lb_cluster_preamble(s, "lbuser", "02:00:00", "8G", 2L,
                            output = "/x/logs/lbuser/%j.out")
  expect_identical(sbatch_lines(p), c(
    "#SBATCH --job-name=lbuser",
    "#SBATCH --account=myproject",
    "#SBATCH --partition=batch",
    "#SBATCH --time=02:00:00",
    "#SBATCH --mem=8G",
    "#SBATCH --cpus-per-task=2",
    "#SBATCH --output=/x/logs/lbuser/%j.out",
    "#SBATCH --qos=normal",
    "#SBATCH --constraint=avx2"))
  lines <- trimws(strsplit(p, "\n", fixed = TRUE)[[1L]])
  ## Every directive before the first command.
  first_cmd <- which(lines == "set -e -o pipefail")
  expect_true(all(which(startsWith(lines, "#SBATCH")) < first_cmd))
  ## The shell setup lines in order, then R_LIBS, then the threads.
  at <- match(c("source /etc/profile", "module load r cmdstan",
                "export R_LIBS='/proj/R lib'", "export OMP_NUM_THREADS=1"), lines)
  expect_false(anyNA(at))
  expect_identical(at, sort(at))
  expect_true(at[[1L]] == first_cmd + 1L)
  expect_true("export CMDSTAN='/proj/cmdstan'" %in% lines)
  expect_true("export LOOBENCH_SITE='mycluster'" %in% lines)
  expect_true("export TMPDIR=/tmp/${USER}_${SLURM_JOB_ID}" %in% lines)
  expect_identical(utils::tail(lines[nzchar(lines)], 1L), "trap 'exit 143' TERM")
  ## The run's cmdstan takes precedence over the site's.
  p2 <- .lb_cluster_preamble(s, "lbuser", "02:00:00", "8G", 2L,
                             runtime = list(cmdstan = "/other"))
  expect_true(grepl("export CMDSTAN='/other'", p2, fixed = TRUE))
  ## cluster_config_for() takes the site object.
  cfg <- cluster_config_for(s, "lbuser", "02:00:00", "8G", 2L, log_dir = "")
  txt <- paste(unlist(cfg$args), collapse = "\n")
  expect_true(grepl("#SBATCH --qos=normal", txt, fixed = TRUE))
})

test_that("a minimal site gives no account, partition, R_LIBS or TMPDIR line", {
  s <- site_entry("tiny", shell_setup = "module load r")
  p <- .lb_cluster_preamble(s, "j", "01:00:00", "4G", 1L)
  expect_identical(sbatch_lines(p), c("#SBATCH --job-name=j", "#SBATCH --time=01:00:00",
                                      "#SBATCH --mem=4G", "#SBATCH --cpus-per-task=1"))
  for (tok in c("R_LIBS=", "TMPDIR", "trap ", "CMDSTAN="))
    expect_false(grepl(tok, p, fixed = TRUE), info = tok)
})

test_that("site_entry() refuses malformed values", {
  expect_error(site_entry("local"), "reserved")
  expect_error(site_entry("1abc"), "start with a letter")
  expect_error(site_entry("a b"), "start with a letter")
  expect_error(site_entry("x", account = "a b"), "white space")
  expect_error(site_entry("x", extra_sbatch = "#SBATCH --qos=normal"), "without \"#SBATCH\"")
  expect_error(site_entry("x", shell_setup = "a\nb"), "one line per element")
  expect_error(site_entry("x", rlibs = c("a", "b")), "rlibs must be one string")
  expect_error(site_entry("x", tmpdir = NA_character_), "tmpdir must be one string")
})

test_that("read_site() reads the built-in sites and names a bad file", {
  expect_identical(read_site("testslurm")$name, "testslurm")
  withr::with_envvar(c(LB_TEST_SITE_CMDSTAN = "/opt/cs"),
                     expect_identical(read_site("testslurm")$cmdstan, "/opt/cs"))
  expect_error(read_site(file.path(tempdir(), "no_such_site.R")), "not found")
  d <- withr::local_tempdir()
  f1 <- file.path(d, "a.R")
  writeLines('x <- 1', f1)
  expect_error(read_site(f1), "must assign a site_entry\\(\\) result to `site`")
  f2 <- file.path(d, "b.R")
  writeLines('site <- site_entry("local")', f2)
  expect_error(read_site(f2), "site file .*b\\.R: .*reserved")
  ## A site file sees site_entry() and base R, nothing of the package.
  f3 <- file.path(d, "c.R")
  writeLines('site <- site_entry(lb_path("x"))', f3)
  expect_error(read_site(f3), "lb_path")
  expect_output(print(read_site("testslurm")), "loobench site: testslurm")
})

test_that("an unknown site name stops with the choices", {
  expect_error(cluster_config_for("nosuchsite"),
               paste0("site must be one of ", paste(.lb_sweep_sites(), collapse = ", ")),
               fixed = TRUE)
  expect_true("testslurm" %in% .lb_sweep_sites())
  expect_error(.lb_cluster_preamble("local", "j", "01:00:00", "4G", 1L), "no sbatch preamble")
  expect_null(cluster_config_for("local", "lbtest", "04:00:00", "16G", 4L))
})

test_that("plan_sweep() and run_sweep() take a site entry", {
  root <- withr::local_tempdir()
  s <- site_entry("mycluster", shell_setup = "module load r", account = "myproject")
  pl <- plan_sweep("sleep", "psis", smoke = TRUE, root = root, site = s)
  expect_identical(pl$args$site, "mycluster")
  expect_identical(pl$args$site_def, s)
  expect_identical(pl$args$site_source, "argument")
  ## The sweep manifest records the entry.
  cl <- pl$plan$cells$sleep
  d <- file.path(root, "m")
  write_sweep_manifest(d, lb_sweep_manifest_entry(pl$args, pl$plan, cl, 1L))
  m <- jsonlite::read_json(file.path(d, "_sweep_manifest.json"))
  expect_identical(m$site, "mycluster")
  expect_identical(m$site_def$entry$account, "myproject")
  ## A built-in name records no entry.
  pl2 <- plan_sweep("sleep", "psis", smoke = TRUE, root = root, site = "testslurm")
  expect_null(pl2$args$site_def)
  expect_null(lb_sweep_manifest_entry(pl2$args, pl2$plan, cl, 1L)$site_def)
  ## A dry run with the entry passes (no login-node stop: not local).
  capture.output(res <- run_sweep("sleep", "psis", smoke = TRUE, root = root,
                                  site = s, dry_run = TRUE))
  expect_identical(res$status, "dry run")
  expect_error(plan_sweep("sleep", "psis", site = list(name = "x")), "site must be one of")
})

test_that("the command line reads --site-file before the sweep", {
  root <- withr::local_tempdir()
  f <- file.path(root, "site.R")
  writeLines('site <- site_entry("mycluster", account = "myproject")', f)
  withr::local_envvar(LOOBENCH_SITE = NA, LOOBENCH_SITE_FILE = NA)
  a <- parse_sweep_args(c("--models", "sleep", "--methods", "psis", "--test",
                          "--site-file", f, "--root", root, "--dry-run"))
  b <- lb_site_file_arg(a)
  expect_identical(b$site, "mycluster")
  expect_identical(b$site_def$account, "myproject")
  expect_identical(attr(b$site_def, "file"), normalizePath(f))
  ## Idempotent, and a list without a site file is unchanged.
  expect_identical(lb_site_file_arg(b), b)
  a2 <- parse_sweep_args(c("--models", "sleep", "--methods", "psis", "--test"))
  expect_identical(lb_site_file_arg(a2), a2)
  ## The sweep body reads it; the dry run passes and the manifest has it.
  capture.output(res <- .lb_run_sweep_args(a, pkg_dir = test_path("..", "..")))
  expect_identical(res$status, "dry run")
  expect_identical(res$args$site %||% b$site, "mycluster")
  ## A bad site file stops before anything is written.
  writeLines('x <- 1', f)
  expect_error(capture.output(.lb_run_sweep_args(a, pkg_dir = test_path("..", ".."))),
               "must assign a site_entry")
})

test_that("LOOBENCH_SITE_DIR makes the site files of a directory built-in sites", {
  d <- withr::local_tempdir()
  writeLines('site <- site_entry("mysite", account = "acct_dir")',
             file.path(d, "mysite.R"))
  withr::with_envvar(c(LOOBENCH_SITE_DIR = d), {
    expect_true("mysite" %in% .lb_builtin_sites())
    expect_true("mysite" %in% .lb_sweep_sites())
    expect_identical(read_site("mysite")$account, "acct_dir")
    expect_identical(attr(read_site("mysite"), "file"),
                     normalizePath(file.path(d, "mysite.R")))
    p <- .lb_cluster_preamble("mysite", "j", "01:00:00", "4G", 1L)
    expect_true(grepl("#SBATCH --account=acct_dir", p, fixed = TRUE))
  })
  withr::with_envvar(c(LOOBENCH_SITE_DIR = NA),
                     expect_false("mysite" %in% .lb_builtin_sites()))
  withr::with_envvar(c(LOOBENCH_SITE_DIR = file.path(d, "no_such_dir")),
                     expect_false("mysite" %in% .lb_builtin_sites()))
})

test_that("a site file in LOOBENCH_SITE_DIR comes before one in inst/sites", {
  d_env <- withr::local_tempdir()
  d_inst <- withr::local_tempdir()
  writeLines('site <- site_entry("dup", account = "from_dir")', file.path(d_env, "dup.R"))
  writeLines('site <- site_entry("dup", account = "from_inst")', file.path(d_inst, "dup.R"))
  writeLines('site <- site_entry("only_inst")', file.path(d_inst, "only_inst.R"))
  testthat::local_mocked_bindings(
    lb_path = function(...) if (identical(c(...), "sites")) d_inst
                            else file.path(tempdir(), "no_such_path"),
    .package = "loobench")
  withr::local_envvar(LOOBENCH_SITE_DIR = d_env)
  expect_identical(read_site("dup")$account, "from_dir")
  expect_identical(sum(.lb_builtin_sites() == "dup"), 1L)
  expect_true("only_inst" %in% .lb_builtin_sites())
  expect_identical(read_site("only_inst")$name, "only_inst")
})
