#' @keywords internal
#'
#' @details
#' `loobench` re-runs the sweeps behind the `cv_diagnostics` case study
#' from `inst/manifest/sweeps.csv`. Entry points: [lb_config()] for
#' runtime settings, [safe_saveRDS()] and the path helpers in `R/io.R`
#' for results-tree writes.
#'
#' # DESCRIPTION caveats
#'
#' DCF files hold no comments, so the open questions about `DESCRIPTION`
#' are here:
#'
#' - The license is provisional: `GPL (>= 3)` is a placeholder.
#'
#' @importFrom stats setNames
"_PACKAGE"

## `.WFN` and `.WARGS` are the names of the arguments that
## `mirai::mirai()` receives in `.lb_run_attempt()`; the expression uses
## them, and R CMD check cannot see that they are bound there.
utils::globalVariables(c(".WFN", ".WARGS"))
