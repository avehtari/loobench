## test-no-duplicate-symbols.R --- the check that refuses a duplicate
## top-level symbol across `R/`.
##
## R has no module system. Every file under `R/` is sourced into one
## namespace, in collation order. A second top-level `name <- ...`
## replaces the first without a warning. The package builds, the
## tests of the file that is sourced last pass, and the callers of the
## replaced function get the other function.
##
## Two examples of such a collision; no other test finds them:
##
##   `.lb_apply_controls`   in `R/master.R` and `R/adapter_integrated.R`:
##                          the master's version replaces the other and
##                          returns FALSE from every integrated
##                          standata builder.
##   `.lb_bridge_suspect`   a second definition, vectorized over a
##                          per-rep frame, next to `R/est_bridge.R`'s
##                          version, which takes one fold result: the
##                          shadowed callers fail with `invalid 'times'
##                          argument` inside `rep(NA_real_, nrow(<list>))`.
##
## This file is the check: parse every `R/*.R`, collect the names of the
## top-level `<-` assignments, and refuse a duplicate. The check parses
## the files because `ls(asNamespace())` holds only the last definition.
## The first definition is not visible there.

lb_r_dir <- function() {
  for (d in c(testthat::test_path("..", "..", "R"), "R", file.path("..", "R")))
    if (dir.exists(d)) return(d)
  NA_character_
}

## The names bound by the top-level `<-` calls of one file. `=` is not
## collected: the package code style allows `<-` only, so a top-level
## `=` is a style defect for a different test to find.
lb_top_level_symbols <- function(path) {
  exprs <- parse(path, keep.source = FALSE)
  out <- lapply(exprs, function(e) {
    if (!is.call(e) || !identical(as.character(e[[1L]]), "<-")) return(NULL)
    lhs <- e[[2L]]
    if (is.symbol(lhs)) as.character(lhs)
    else if (is.character(lhs) && length(lhs) == 1L) lhs   # `"%||%" <- ...`
    else NULL
  })
  out <- unlist(out, use.names = FALSE)
  if (is.null(out)) character(0) else out
}

test_that("the symbol collector finds the definitions it is meant to find", {
  ## A collector that returns nothing makes the check below always pass.
  ## Test it on the package's own files first.
  d <- lb_r_dir()
  skip_if_not(!is.na(d), "no R/ directory")
  utils_syms <- lb_top_level_symbols(file.path(d, "utils.R"))
  expect_true("%||%" %in% utils_syms)
  expect_true(".lb_bridge_suspect" %in%
                lb_top_level_symbols(file.path(d, "est_bridge.R")))

  ## And on a file this test writes, so the test checks the shape of the
  ## result independently of the package's current contents.
  f <- file.path(withr::local_tempdir(), "x.R")
  writeLines(c("a <- 1", "`%+%` <- function(x, y) x + y",
                "f <- function() { inner <- 2; inner }",
                "if (TRUE) not_top_level <- 3"), f)
  expect_identical(lb_top_level_symbols(f), c("a", "%+%", "f"))
})

test_that("no symbol is defined twice at the top level of R/", {
  d <- lb_r_dir()
  skip_if_not(!is.na(d), "no R/ directory")
  files <- sort(list.files(d, pattern = "\\.R$", full.names = TRUE))
  expect_gt(length(files), 10L)

  syms <- lapply(files, lb_top_level_symbols)
  tab <- data.frame(symbol = unlist(syms, use.names = FALSE),
                    file = rep(basename(files), lengths(syms)),
                    stringsAsFactors = FALSE)
  expect_gt(nrow(tab), 100L)

  dup <- sort(unique(tab$symbol[duplicated(tab$symbol)]))
  ## Compared as a sentence, so a failure names the symbol and both
  ## files instead of printing a bare `FALSE`.
  report <- paste(vapply(dup, function(s)
    sprintf("%s (%s)", s, paste(tab$file[tab$symbol == s], collapse = " + ")),
    character(1)), collapse = "; ")
  expect_identical(report, "")
})
