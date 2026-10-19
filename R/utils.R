## utils.R --- small internal helpers shared across the package.

#' Null-coalescing operator
#'
#' Returns `b` when `a` is `NULL` or has length zero, otherwise `a`.
#' Defined once here; do not redefine in other files
#' (`tests/testthat/test-no-duplicate-symbols.R` rejects duplicate
#' symbols).
#'
#' @param a,b Any R objects.
#' @return `a` unless it is `NULL` or empty, in which case `b`.
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
