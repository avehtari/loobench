## helper-sites.R --- skip a test that needs a built-in site file that
## this copy of the package does not have. A built-in site is a file
## `<name>.R` in `LOOBENCH_SITE_DIR` or in `inst/sites/`; a copy of the
## package can hold more site files than another one.
skip_if_no_site <- function(name)
  testthat::skip_if_not(name %in% .lb_builtin_sites(),
                        sprintf("no built-in site file '%s'", name))

## A second SLURM site for the tests that need two different preambles:
## it sets every field that the `testslurm` site leaves empty.
lb_test_site <- function()
  site_entry("testsite",
             shell_setup = c("module purge", "module load r-env"),
             account = "acct_test", partition = "small",
             rlibs = "/opt/r/library", cmdstan = "/opt/cmdstan")
