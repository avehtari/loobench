## helper-sites.R --- site entries for the tests.

## A second SLURM site for the tests that need two different preambles:
## it sets every field that the `testslurm` site leaves empty.
lb_test_site <- function()
  site_entry("testsite",
             shell_setup = c("module purge", "module load r-env"),
             account = "acct_test", partition = "small",
             rlibs = "/opt/r/library", cmdstan = "/opt/cmdstan")
